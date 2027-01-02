"""
Deployment of constellations: when the satellites of a design are developed,
produced, launched, and replaced, which dates their costs (see `CostModel`)
and sets the satellites that observe in each phase of the mission, for
measures of capability over the mission rather than of the full
constellation alone.

A `DeploymentSchedule` holds the rates and durations of a study (the
mission, the design life of satellites, the development and production of
each type of satellite, and the launch cadence and capacity), from which
each design's `Deployment` follows: a design of more satellites and planes
takes longer to produce and launch. A deployment is planned with a policy
that restores the failures of its satellites or not (see
`RestorationPolicy`), and its spares, and simulates a mission
(`Deployment.simulate`) with the failures of its satellites and launches
(see `FailureModel`), drawn for each replicate: the `MissionHistory` of
what is produced and launched, which a `CostModel` prices, and of the
satellites that operate. Their changes divide the mission into phases
(`MissionHistory.phases`) of constant sets of operating satellites, each
evaluated over the study's representative period (`evaluate_phases`, which
states what these quasi-static phases assume) and combined over the mission
(`summarize_phases`), such as the time-weighted
mean of a metric and the time until it first meets a requirement.

A deployment may be staged (see `Stage`): planes that are produced and
launched only if a rule decides to, at times during the mission, from what
it knows then (see `Decision`, which includes the capability of the
satellites in orbit), such as a second plane that is launched only if the
mission turns out to need it. Whether and how to stage a deployment
is a decision of a design, whose flexibility (the cost saved where a stage
is not needed, against the capability lost by deferring it where it is) the
analyses of a study compare with deployments that are not staged.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
import numbers
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from ..._core.warnings import warn as _warn
from ...schemas import Satellite
from ._per_type import per_type, per_type_values
from .constellations import layout_of
from .events import (
    Launch,
    PlannedPlane,
    Production,
    _Manifest,
    _split,
)
from .failures import FailureModel, RestorationPolicy
from .mission import Capability, Decision, MissionHistory, Phase
from .propellant import PropellantSupply, check_propellant
from ..processes import Threshold
from .simulation import Sampler, Sampling, Simulation, check_sampling
from .respacing import PlaneSpacing
from .parking import ParkingOrbit, plan_parking
from .resupply import JointResupply, check_orders
from .servicing import check_servicing
from .transfers import MissionTransfers, TransferPlanner, check_transfers
from ..values import Values


def _indices(value: Any) -> tuple[int, ...]:
    """Gets planes (an index, or a sequence of them) as a tuple of indices."""
    if isinstance(value, numbers.Integral) or np.ndim(value) == 0:
        value = (value,)
    return tuple(int(plane) for plane in value)


@dataclass(frozen=True)
class Stage:
    """
    A stage of a deployment (see `DeploymentSchedule.plan`): planes that are
    deployed only if (and when) a rule decides to. At each of its `times`
    (years after the first launch) until it is deployed, the rule is given
    what is known then (see `Decision`) and returns whether to deploy the
    stage. A deployed stage's satellites are produced on their type's line
    `lead_years` after the decision (after the work before them), and
    launched at the next launch slots (in as many launches as they need, see
    `DeploymentSchedule`); they are then replaced at the end of their design
    life and restored if they fail, as the satellites of other planes. A
    stage that is not deployed is neither produced nor launched, and its
    satellites never operate; but a type of satellite whose planes are all
    staged is still developed, and costs its development (see
    `CostModel.estimate`), whether or not its stages are deployed: the cost
    of the option to deploy them.

    A rule that depends on the values of a design (such as an uncertain
    parameter or a value of a scenario, known by the time of the decision)
    reads them from the design, as stages made for each design (see
    `MissionPlan`) can: for example, `Stage([1], 1.0, lambda decision:
    design.decorrelation_time < timedelta(hours=6))`. A rule may instead
    read what the satellites in orbit achieve (see `Decision.capability`),
    as a mission that does not know such values measures them: for example,
    `Stage([1], 1.0, lambda decision: decision.capability["accurate"] <
    50)`, which deploys the plane if the satellites operating then sample
    fewer than half the points accurately. A rule may also read an
    uncertain process in time (see `Uncertain.process`), such as the demand
    for a service: a `Threshold` of it (`Stage([1], DECISIONS,
    Threshold(design.demand, ">", capacity))`), whose stages are decided in
    every scenario of the process at once (see
    `Deployment.planned_scenarios`), or a function that reads it
    (`Decision.value`), simulated one scenario at a time.

    A stage may also be decided when a failure is known (`on_failure`), as a launch
    on need: whenever a satellite or a launch of the mission fails, the policy's
    `detection_years` after it. Without other `times`, and without a rule, the first
    failure deploys it. A rule may wait for more, such as `Stage([6], rule=lambda
    decision: decision.satellites_operating < 22, on_failure=True)`, whose plane is
    launched once fewer than 22 satellites operate.

    A stage without planes is a decision alone, which deploys no
    satellites: such as to build ground stations if a partner defects (see
    `GroundCost.staged`). Stages decided at the same time (with the same
    lead) are deployed together, so that their planes share launches if the
    schedule shares launches (see `DeploymentSchedule.planes_per_launch`),
    but for stages that reconfigure planes, deployed in turn.

    A stage may instead reconfigure planes into its own (`reconfigure`),
    such as a shell of a constellation into a larger one: when it is
    deployed (`lead_years` after the decision), the satellites launched to
    the planes reconfigured move to the positions of the stage's planes, in
    order (by plane and position), arriving `transfer_years` later with
    the lives they have left (see `MissionHistory.moves`); only the
    positions they do not fill are produced and launched. They also keep their
    instruments, so that the satellites of all of these planes must have
    instruments of the same names. The planes
    reconfigured are then retired: their other satellites and their spares
    in orbit stop operating, their failures are no longer restored, and
    their planned replacements replace the satellites moved from them, in
    their new positions (and are not launched for positions whose
    satellites were not moved). A satellite whose launch is late (see
    `FailureModel`) is launched to its new position, if the plane is
    reconfigured before it flies. A plane that several stages reconfigure
    moves with the first of them decided that deploys before the mission
    ends. A stage may reconfigure the planes of one decided before it,
    whose satellites still on their way there first arrive and then move
    on. A satellite that is not operating when the
    reconfiguration begins does not move, and its new position awaits
    restoration (if the policy restores failures) or its planned
    replacement. The maneuvers cost what the cost model gives for each
    satellite moved (see `OperationsCost.per_move`), and their delta-v
    sizes the satellites' propellant (such as `SpacecraftSizing.other_delta_v`
    of `tatc.sizing.compute_transfer_delta_v`, in a `MissionPlan`). With
    `transfer_years` of `None`, the time of each satellite is computed from its
    orbit, that of its new position, and the delta-v of the transfers of the
    plan, which also sizes it (see `MissionTransfers.delta_v`).

    Args:
        planes (Sequence[int] | int): The planes of the stage (their indices,
            in the order of the layouts' planes, such as integers of numpy),
            produced in this order (on their types' lines) and launched in
            the order they are ready, or none for a decision alone (such as
            to build ground stations, see `GroundCost.staged`).
        times (float | Sequence[float] | None): The times of the decisions, in
            years after the first launch (a number, or a sequence or array of
            them), or `None` for the first launch or, of a stage decided on
            failures (`on_failure`), for no others.
        rule (Callable | None): A function of a `Decision` that returns
            whether to deploy the stage, or `None` to deploy it at the first
            time (a planned delay).
        lead_years (float): The time from a decision to the start of the
            production of the stage's satellites (such as to procure
            long-lead items), and of a reconfiguration.
        reconfigure (Sequence[int] | int): The planes whose satellites move
            into the stage's planes when it is deployed (of the same type, and
            with the same instruments), which are then retired, or none.
        transfer_years (float | None): The time the satellites of a
            reconfiguration take to move, or `None` to compute it for each (see
            `MissionTransfers`).
        on_failure (bool): Whether the stage is also decided each time that a
            failure of a satellite (also of a spare that waits in orbit, if they
            age) or a launch is known.
    """

    planes: Sequence[int] | int
    times: float | Sequence[float] | None = None
    rule: Callable[[Decision], bool] | None = None
    lead_years: float = 0.0
    reconfigure: Sequence[int] | int = ()
    transfer_years: float | None = 0.0
    on_failure: bool = False

    def __post_init__(self):
        planes = _indices(self.planes)
        if not planes and _indices(self.reconfigure):
            raise ValueError("a stage that reconfigures planes needs planes")
        if len(set(planes)) != len(planes) or min(planes, default=0) < 0:
            raise ValueError("the planes of a stage must be distinct indices")
        times = self.times
        if times is None:
            times = () if self.on_failure else 0.0
        if isinstance(times, numbers.Real) or np.ndim(times) == 0:
            times = (times,)
        times = tuple(sorted(float(time) for time in times))
        if (not times and not self.on_failure) or min(times, default=0) < 0:
            raise ValueError("a stage needs times of decisions, not negative")
        if self.lead_years < 0:
            raise ValueError("lead_years must not be negative")
        if self.transfer_years is not None and self.transfer_years < 0:
            raise ValueError("transfer_years must not be negative")
        reconfigure = _indices(self.reconfigure)
        if len(set(reconfigure)) != len(reconfigure) or min(reconfigure, default=0) < 0:
            raise ValueError("the planes reconfigured must be distinct indices")
        if set(reconfigure) & set(planes):
            raise ValueError("a stage does not reconfigure its own planes")
        object.__setattr__(self, "reconfigure", reconfigure)
        object.__setattr__(self, "planes", planes)
        object.__setattr__(self, "times", times)


@dataclass
class Deployment:
    """
    The planned deployment of a constellation: its development, production,
    launches, and planned replacements (see `DeploymentSchedule.plan`),
    without failures, and the policy with which it restores the failures of
    its satellites (see `simulate`).
    """

    schedule: DeploymentSchedule
    """DeploymentSchedule: The schedule of the deployment."""
    planes: list[PlannedPlane] = field(default_factory=list)
    """list[PlannedPlane]: The planes, in the order of the layouts' planes:
    the type of their satellites, the number of satellites of the layout,
    and of spares in orbit."""
    development: dict[Any, float] = field(default_factory=dict)
    """dict: The end of the development of each type of satellite (years)."""
    production: list[Production] = field(default_factory=list)
    """list[Production]: The production of the satellites, in order (of a
    sustained constellation, also of replacements launched after the end of
    the mission, see `DeploymentSchedule`)."""
    launches: list[Launch] = field(default_factory=list)
    """list[Launch]: The launches (and planned replacements) of the mission,
    in order."""
    upcoming: list[Launch] = field(default_factory=list, repr=False, compare=False)
    """list[Launch]: The planned replacements of a sustained constellation that are
    due after the end of the mission, and so not launched, if its policy anticipates
    satellites that run out of propellant (see
    `RestorationPolicy.anticipation_years`)."""
    masses: dict[Any, float | None] = field(default_factory=dict)
    """dict: The mass (kg) of each type of satellite, if given."""
    plane_values: list[Any] = field(default_factory=list)
    """list: The values of each plane in the design (see `Plane`), in the
    order of `planes`, as given to functions of the schedule of a plane."""
    stages: tuple[Stage, ...] = ()
    """tuple[Stage, ...]: The stages deployed only if their rules decide to
    (whose planes the production and launches above do not include)."""
    policy: RestorationPolicy = field(default_factory=RestorationPolicy)
    """RestorationPolicy: The policy for failed satellites, whose spares in
    orbit the planes above include (and whose spares on the ground its
    simulations produce, see `simulate`)."""
    capability: Capability | None = field(default=None, repr=False, compare=False)
    """Capability | None: The capability of the satellites, which the rules
    of stages may read at their decisions (see `Decision.capability`) in
    every simulation of the deployment (given to `DeploymentSchedule.plan`,
    as the evaluations of an `ObservationStudy` with a `MissionPlan` give
    it)."""
    transfers: MissionTransfers | None = None
    """MissionTransfers | None: The transfers of the satellites between orbits,
    if any, as from the injection orbits of their launches."""
    planner: TransferPlanner | None = field(default=None, repr=False, compare=False)
    """TransferPlanner | None: The planner of these transfers, from the orbits of
    the satellites."""
    spacing: PlaneSpacing | None = field(default=None, repr=False, compare=False)
    """PlaneSpacing | None: The places of the satellites left in a plane after
    others fail, if they move (see `RestorationPolicy.respacings`)."""
    parking: list[ParkingOrbit] = field(default_factory=list, repr=False, compare=False)
    """list[ParkingOrbit]: The parking orbits of spares, those of each type of satellite
    in turn (see `RestorationPolicy.resupply`)."""
    propellant: PropellantSupply | None = None
    """PropellantSupply | None: The propellant of the satellites, if it limits their
    lives."""
    servicing: TransferPlanner | None = field(default=None, repr=False, compare=False)
    """TransferPlanner | None: The planner of the travel of servicers, if it is computed
    (see `ServicingPolicy.travel_years`)."""
    _planned: MissionHistory | None = field(
        default=None, init=False, repr=False, compare=False
    )
    _scenarios: dict = field(
        default_factory=dict, init=False, repr=False, compare=False
    )

    @property
    def begin(self) -> float:
        """float: The first launch, which begins the mission (years)."""
        return min(launch.time for launch in self.launches)

    @property
    def end(self) -> float:
        """float: The end of the mission (years)."""
        return self.begin + self.schedule.years

    @property
    def deployed(self) -> float:
        """float: The time by which every satellite of the first generation
        is launched, and has reached its place (years): of the planes that
        are not staged, and of the stages that their rules deploy, in the
        history of the mission without failures (see `planned` and
        `MissionHistory.deployed`, which is infinite if the deployment does
        not finish within the mission)."""
        return self.planned().deployed

    @property
    def units(self) -> dict[Any, int]:
        """dict: The satellites of each type that the plan produces: of the
        planes that are not staged (with their spares in orbit) and their
        planned replacements (and, of a sustained constellation, those in
        production at the end of the mission), but not the spares on the
        ground of the policy, the planes of stages, or restorations, which
        its simulations produce (see `planned`, whose production a
        `CostModel` prices)."""
        units: dict[Any, int] = {}
        for batch in self.production:
            if not self.schedule.sustained or batch.begin < self.end:
                units[batch.kind] = units.get(batch.kind, 0) + batch.satellites
        return units

    def instrument_names(self) -> dict[tuple[int, int], tuple[str, ...]] | None:
        """
        Gets the instruments of the satellite at each position of each plane.

        Returns:
            dict | None: the names of the instruments of each, by plane and position, or
                `None` if the satellites are not given (see `capability`), or given by
                their names
        """
        satellites = [] if self.capability is None else self.capability.satellites
        if not satellites or not all(isinstance(s, Satellite) for s in satellites):
            return None
        places = [
            (plane, position)
            for plane, (_, built, _) in enumerate(self.planes)
            for position in range(built)
        ]
        if len(places) != len(satellites):
            raise ValueError(
                f"expected {len(places)} satellites for the planes, not {len(satellites)}"
            )
        return {
            place: tuple(dict.fromkeys(item.name for item in satellite.instruments))
            for place, satellite in zip(places, satellites)
        }

    def check_instruments(self) -> None:
        """
        Checks that satellites have the critical instruments of the policy (see
        `RestorationPolicy.critical_instruments`), and that those that a stage moves
        have the instruments of their new positions (see `Stage.reconfigure`), if the
        satellites are given.

        Raises:
            ValueError: If none has one of them, or a stage moves satellites to
                positions of others with different instruments.
        """
        critical = set(self.policy.critical_instruments)
        moving = [stage for stage in self.stages if stage.reconfigure]
        names = self.instrument_names() if critical or moving else None
        if names is None:
            return
        unknown = critical - {name for items in names.values() for name in items}
        if unknown:
            raise ValueError(
                f"no satellites have critical instruments named {sorted(unknown)}"
            )
        for stage in moving:
            # (of any position, as which satellites move to which depends on those
            # launched by then)
            planes = {*stage.planes, *stage.reconfigure}
            carried = {
                frozenset(items)
                for (plane, _), items in names.items()
                if plane in planes
            }
            if len(carried) > 1:
                raise ValueError(
                    "a stage reconfigures planes of satellites with the instruments of "
                    + "those of its own planes, which they keep, not "
                    + " and ".join(str(items) for items in sorted(map(sorted, carried)))
                )

    def simulate(
        self,
        model: FailureModel | None = None,
        seed: int | Sequence[int] | None = None,
        *,
        scenario: int | None = None,
    ) -> MissionHistory:
        """
        Simulates the mission: the deployment, with the failures of its
        satellites and launches (drawn from a seed of a replicate, such as an
        uncertain parameter, see `Uncertain.seed`) and the restoration of
        failed satellites by its policy (see `policy`, whose spares in orbit
        the plan produces and launches with their planes, and whose spares
        on the ground the simulation produces after the planes of the plan).
        Without a seed, nothing fails (but the spares are still produced),
        with a warning if a model of failures is given.
        To simulate another policy, plan the deployment with it (see
        `DeploymentSchedule.plan`).

        A satellite's life is drawn when it is launched (or takes the place
        of a failed one), from uniform numbers of a random number generator
        seeded by the seed and its plane, position, and generation; the
        success of a planned launch (of the deployment, or a replacement)
        from one seeded by its plane, the position of its first satellite,
        and its generation; and that of a launch of restorations or spares
        from one seeded by its plane and its order among them: with common
        random numbers, the satellite at the same position of the same plane
        fails at the same age in the same replicate of every design. The delay of
        each launch, and the stand-down after one that fails, are drawn likewise (see
        `FailureModel`), and that of each batch of satellites by its order among
        those of its type, and whether a failure can be repaired and the times of its
        servicing, by its order among those of its satellite. Spares
        in orbit do not age or fail (unless `FailureModel.spare_aging`) until
        they take a failed satellite's place, which they then hold (and which
        planned replacements replace).

        A planned replacement (at the end of a design life) whose launch
        fails is not flown again: the satellite it would replace operates
        until it fails (and is then restored, by a policy that restores
        failures).

        The rules of stages that read uncertain processes in time (see
        `Threshold` and `Decision.value`) read them in a `scenario` (see
        `planned_scenarios` for every scenario at once).

        Args:
            model (FailureModel | None): The failures, or `None` for none.
            seed (int | Sequence[int] | None): The seed of the replicate (or
                a sequence of integers, such as the seed and the index of a
                history, see `simulate_many`), or `None` for no failures.
            scenario (int | None): The scenario of the processes that the
                rules of stages read, or `None` for the only one.

        Returns:
            MissionHistory: the history of the mission
        """
        model = model or FailureModel()
        if seed is None and model.is_random:
            _warn(
                "nothing fails or is late without a seed: give the simulation of "
                + "failures one"
            )
        return Simulation(self, model, seed, scenario=scenario).run()

    def scenario_count(self) -> int:
        """
        Gets the number of scenarios of the uncertain processes that the
        rules of the stages read as thresholds (see `Threshold`), 1 without
        them.

        Returns:
            int: the number of scenarios

        Raises:
            ValueError: if the thresholds read paths of different numbers of
                scenarios.
        """
        counts = {
            stage.rule.paths.count
            for stage in self.stages
            if isinstance(stage.rule, Threshold)
        }
        if len(counts) > 1:
            raise ValueError(
                f"the rules of the stages read paths of {sorted(counts)} scenarios"
            )
        return counts.pop() if counts else 1

    def decisions(self, scenarios: int | None = None) -> np.ndarray:
        """
        Gets the time at which each stage is deployed in each scenario
        without failures (as `MissionHistory.decided`, years from the start
        of development, `NaN` if it is not): of stages without rules (at
        their first time) or with thresholds of processes (see `Threshold`),
        for every scenario at once, as the first of their decisions before
        the end of the mission at which the threshold holds; and otherwise
        by simulating each scenario (see `simulate`), as rules that read the
        history or capability of the mission need.

        Args:
            scenarios (int | None): The number of scenarios, or `None` for
                those of the thresholds (see `scenario_count`).

        Returns:
            numpy.ndarray: a row per scenario and a column per stage
        """
        count = self.scenario_count() if scenarios is None else int(scenarios)
        if count < 1:
            raise ValueError("decisions need at least one scenario")
        decided = np.full((count, len(self.stages)), np.nan)
        if not all(
            stage.rule is None or isinstance(stage.rule, Threshold)
            for stage in self.stages
        ):
            for k in range(count):
                history = self.simulate(scenario=k)
                decided[k] = [np.nan if t is None else t for t in history.decided]
            return decided
        begin, end = self.begin, self.end
        for index, stage in enumerate(self.stages):
            # the times of the decisions, as the simulation dates them
            times = np.array([begin + time for time in stage.times])
            times = times[times < end]
            if len(times) == 0:
                continue
            if stage.rule is None:
                decided[:, index] = times[0]
                continue
            found = stage.rule.decide(times - begin)
            decided[:, index] = np.where(
                found >= 0, times[np.maximum(found, 0)], np.nan
            )
        return decided

    def planned_scenarios(self, scenarios: int | None = None) -> list[MissionHistory]:
        """
        Gets the history of the mission without failures in each scenario of
        the uncertain processes that the rules of its stages read (see
        `Threshold` and `decisions`), such as the demand that decides when
        each stage of a staged deployment is deployed. Scenarios whose stages
        are deployed at the same times share one history (the same object),
        simulated once with these decisions, so that many scenarios (such as
        10,000 paths of demand) cost as many simulations as the different
        decisions they make; their costs (see `CostModel.estimate`) and
        income (see `Economics.scenarios`) are then estimated once. The
        histories are kept for the next call (of the same scenarios).

        Args:
            scenarios (int | None): The number of scenarios, or `None` for
                those of the thresholds (see `scenario_count`).

        Returns:
            list[MissionHistory]: the history of each scenario
        """
        count = self.scenario_count() if scenarios is None else int(scenarios)
        if count in self._scenarios:
            return list(self._scenarios[count])
        decided = self.decisions(count)
        rows, inverse = np.unique(
            np.nan_to_num(decided, nan=-np.inf), axis=0, return_inverse=True
        )
        histories = [
            Simulation(
                self,
                FailureModel(),
                None,
                fixed=[None if np.isinf(t) else float(t) for t in row],
            ).run()
            for row in rows
        ]
        planned = [histories[k] for k in np.asarray(inverse).ravel()]
        self._scenarios = {count: planned}  # (the last, for its cash flows)
        return list(planned)

    def planned(self) -> MissionHistory:
        """
        Gets the history of the mission without failures (see `simulate`),
        simulated once: its deployment, with the stages that their rules
        deploy and the spares of its policy, whose costs a `CostModel`
        estimates (see `CostModel.estimate`).

        Returns:
            MissionHistory: the history
        """
        if self._planned is None:
            self._planned = self.simulate()
        return self._planned

    def simulate_many(
        self,
        model: FailureModel | None = None,
        seed: int | None = None,
        *,
        histories: int = 1,
        sampling: Sampling = "stratified",
        stress: float = 1.0,
        launch_stress: float | None = None,
    ) -> list[MissionHistory]:
        """
        Simulates several histories of the mission in a replicate (see
        `simulate`), history `k` drawn from the seed and `k`, so that, with
        common random numbers, the same history of the same replicate draws
        the same failures in every design. Without a seed, the one history
        without failures (of one history only).

        The failures of the histories are stratified by default
        (`"stratified"`: a Latin hypercube over the histories, in which each
        life and launch of each history draws from its own stratum of its
        distribution, see `Lifetime.from_uniform`), which spreads the
        histories over the distributions of the failures and estimates the
        means of the measures of the mission more precisely than independent
        histories (`"random"`), several times so for missions of a few
        satellites or many, at no cost.

        With a `stress`, the failures are drawn from stressed distributions
        for importance sampling, which samples rare outcomes (such as the
        loss of several satellites of a reliable constellation) more often:
        the hazards of the lives of the satellites times the stress, and the
        probability that a launch fails times the `launch_stress` (by
        default the stress, at most 0.5). Each history is weighted by its
        likelihood ratio (`MissionHistory.weight`, see `Lifetime.stressed`),
        which `summarize_histories` applies to every statistic. A stress
        that samples the outcomes of interest about as often as the others
        estimates their probabilities (and the quantiles of their tails)
        with far fewer histories; too large a stress makes a few weights
        dominate (see the effective number of histories).

        Many histories of the failures of a replicate, whose sample of
        targets (the expensive part of an evaluation) they share, measure the
        risk of a mission at little cost (see `evaluate_histories` and
        `PhaseCache`).

        Args:
            model (FailureModel | None): The failures, or `None` for none.
            seed (int | None): The seed of the replicate, or `None` for the
                one history without failures.
            histories (int): The number of histories.
            sampling (str): `"stratified"` or `"random"`.
            stress (float): The factor of the hazards of stressed failures.
            launch_stress (float | None): The factor of the probability that
                a launch fails, or `None` for the stress.

        Returns:
            list[MissionHistory]: the histories

        Raises:
            ValueError: if the histories are fewer than 1 (or more than 1
                without a seed), the sampling is unknown, or a stress is not
                positive.
        """
        check_sampling(histories, sampling, stress, launch_stress)
        if seed is None:
            if histories > 1:
                raise ValueError(
                    "histories of failures need a seed: without one, the one "
                    + "history without failures"
                )
            return [self.simulate()]
        model = model or FailureModel()
        launch_stress = stress if launch_stress is None else launch_stress
        # the permutations of the strata, shared by the histories of the replicate
        orders: dict = {}
        return [
            Simulation(
                self,
                model,
                (seed, k),
                (
                    Sampler(seed, k, histories, orders)
                    if sampling == "stratified"
                    else None
                ),
                stress,
                launch_stress,
            ).run()
            for k in range(histories)
        ]

    def _expected_metrics(
        self,
        model: FailureModel | None = None,
        seed: int = 0,
        *,
        histories: int = 1000,
        sampling: Sampling = "stratified",
    ) -> dict[str, float]:
        """
        Estimates the expected measures of the mission (see
        `MissionHistory.metrics`, such as its `availability`) from many
        simulated histories (see `simulate_many`), without evaluating their
        phases: precise and cheap, as the expected values of control
        variates (see `summarize_histories`, and the `controls` of
        `Failures`).
        """
        simulated = self.simulate_many(
            model, seed, histories=histories, sampling=sampling
        )
        rows = pd.DataFrame([history.metrics() for history in simulated])
        return {column: float(rows[column].mean()) for column in rows.columns}

    def phases(self, satellites: Sequence[Satellite | str]) -> list[Phase]:
        """
        Gets the phases of the mission without failures (see
        `MissionHistory.phases`), each evaluated over the same window (see
        `evaluate_phases`).

        Args:
            satellites (Sequence[Satellite | str]): The satellites (or their
                names), in the order of the planes.

        Returns:
            list[Phase]: the phases, in order
        """
        return self.planned().phases(satellites)


def _get_fleets(layout: Any, kind: Any = None) -> dict[Any, Any]:
    """
    Gets the layouts of each type of satellite of a deployment (see
    `DeploymentSchedule.plan`): a mapping of types to layouts, or a layout of
    one type.
    """
    # a mapping of types to layouts (the values of a layout are a mapping too)
    if isinstance(layout, Mapping) and not isinstance(layout, Values):
        return dict(layout)
    return {kind: layout}


def get_satellite_kinds(layout: Any, kind: Any = None) -> list[Any]:
    """
    Gets the type of each satellite of a deployment's layouts (see
    `DeploymentSchedule.plan`), in the order of their planes (that of the
    satellites of its capability, see `Capability`).

    Args:
        layout (Any): The layout (or layouts) of the satellites, or a mapping
            of types of satellites to layouts.
        kind (Any): The type of the satellites of a layout.

    Returns:
        list[Any]: the type of each satellite
    """
    return [
        name
        for name, item in _get_fleets(layout, kind).items()
        for plane in layout_of(item).planes()
        for _ in range(plane.satellites)
    ]


def _check_stages(stages: Sequence[Stage], planes: Sequence[PlannedPlane]) -> None:
    """Checks that stages are of planes of a deployment, and reconfigure those of the type
    of their own."""
    used = {plane for stage in stages for plane in stage.planes + stage.reconfigure}
    unknown = sorted(used - set(range(len(planes))))
    if unknown:
        raise ValueError(f"stages of planes that the layouts do not have: {unknown}")
    for stage in stages:
        kinds = {planes[plane].kind for plane in stage.planes + stage.reconfigure}
        if stage.reconfigure and len(kinds) > 1:
            raise ValueError(
                "a stage reconfigures planes of the type of its own planes"
            )


def _get_planner(
    deployment: Deployment, transfers: MissionTransfers
) -> TransferPlanner:
    """Gets the planner of transfers between the orbits of the satellites of a
    deployment, whose first launch is at the start of the period of its capability."""
    capability = deployment.capability
    return TransferPlanner(
        transfers,
        deployment.planes,
        capability.satellites,
        None if capability.period is None else capability.period[0],
    )


def _plan_transfers(deployment: Deployment) -> None:
    """Plans the transfers of a deployment, and checks that spares in orbit can take the
    place of any satellite."""
    policy = deployment.policy
    if deployment.capability is None:
        raise ValueError("transfers need the capability of the satellites")
    deployment.planner = _get_planner(deployment, deployment.transfers)
    if policy.restore and policy.drift_years is None:
        # (also without spares planned, as a restoration may become one, so that
        # whether a design is feasible does not depend on the failures that a
        # simulation draws)
        for index, plane in enumerate(deployment.planes):
            if plane.satellites > 0:
                deployment.planner.spare(index)


def _check_windows(deployment: Deployment) -> None:
    """Warns if the windows of a mission whose satellites observe in transfer miss even
    the longest transfer, so that these orbits are evaluated at dates after it."""
    windows = deployment.capability.windows
    first = min(launch.time for launch in deployment.launches)
    spans = [
        (launch.time - first, arrival - first)
        for launch in deployment.launches
        if launch.transfers
        for arrival in launch.arrivals
    ]
    start, end = max(spans, key=lambda span: span[1] - span[0], default=(0.0, 0.0))
    interval = windows.mission_years / windows.count
    dates = (np.arange(windows.count) + 0.5) * interval
    if spans and not np.any((dates >= start) & (dates <= end)):
        _warn(
            f"satellites observe in transfer for at most {end - start:.2g} years, and "
            + f"none of the windows of the mission, {interval:.2g} years apart, is "
            + "during the longest transfer: give the plan shorter window_years"
        )


def _plan_servicing(deployment: Deployment) -> None:
    """Plans the travel of the servicers of a deployment, if it is computed, and checks
    that they can do what its policy asks of them."""
    servicing = deployment.policy.servicing
    if servicing.travel_years is None:
        if deployment.capability is None:
            raise ValueError(
                "the travel of servicers needs the capability of the satellites"
            )
        deployment.servicing = deployment.planner or _get_planner(
            deployment, MissionTransfers()
        )
    check_servicing(servicing, deployment.propellant is not None, deployment.servicing)


def _plan_resupply(deployment: Deployment, manifest: _Manifest) -> None:
    """Checks that launches carry the orders of spares of a deployment, and plans its
    parking orbits, if its policy has any."""
    policy, planes = deployment.policy, deployment.planes
    joint = isinstance(policy.resupply, JointResupply)
    if joint:
        kinds = [plane.kind for plane in planes if plane.satellites > 0]
        policy.resupply.check(list(dict.fromkeys(kinds)))
    for index, plane in enumerate(planes):
        if plane.satellites > 0:
            check_orders(
                policy.resupply_of(plane.kind),
                index,
                plane.satellites,
                math.inf if joint else manifest.capacity(index),
            )
    deployment.parking = plan_parking(
        {name: policy.resupply_of(name) for name in deployment.development},
        planes,
        deployment.capability,
        shared=joint,
    )


@dataclass(frozen=True)
class DeploymentSchedule:
    """
    A schedule of the deployment of constellations, from rates and
    durations, so that each design's deployment follows from its satellites
    and planes (see `plan`). Times are in years from the start of
    development.

    * Each type of satellite is developed over `development_years` (one for
      every type, or one for each).
    * Its satellites are then produced on one line at `production_rate`
      satellites a year (or at once, if `None`), plane by plane, in the
      order of the layouts' planes (or of `order`), with the spares in orbit
      of the deployment's policy. The line also produces, after the work
      before them, the spares on the ground of the policy, the planes of
      stages that are deployed, and the satellites that restore failed ones
      (see `RestorationPolicy` and `Stage`). Or, with `lot_years`, the
      satellites of each plane (and each batch of spares, restorations, and
      replacements) are produced as a lot over that time, apart from the
      others (as on parallel lines, or by a supplier), just before the
      plane's first launch: the lots of planes launched in turn overlap.
    * Each plane is launched when its satellites are ready, in as many
      launches as its satellites need (given a `launch_capacity` in number
      or mass, or one per plane), at most one every `launch_interval` years,
      in the order the planes are ready. With `planes_per_launch` above 1
      (or `None`), a launch carries the satellites of several planes of a
      type deployed together (of the plan, or of a stage), as satellites
      that drift from the plane of their launch to their own (or launched
      to planes that a launcher reaches in turn): each launch is filled in
      the order the planes are ready, up to its capacity, and flies once
      its satellites are all ready. They operate from their launch, unless the
      deployment is planned with their transfers (see `MissionTransfers`),
      which compute when each arrives, and with which planes of different
      inclinations do not share a launch. The records of such a launch (one for
      each plane, see `Launch.vehicle`) are one launch, priced, counted,
      and failing together, whose satellites are replaced together.
    * The mission lasts `years` from the first launch. Satellites are
      replaced at the end of their `design_life` (one for every type, or one
      for each; if before the end of the mission): those at the positions of
      the layout that each launch carries, not its spares in orbit, which do
      not age (see `Deployment.simulate`). Each replacement is produced at
      the production rate just before it is needed (planned apart from the
      line, so that replacements do not wait for each other) and launched
      at the next launch slot then (keeping the launch interval), and is
      replaced in turn a design life after its launch. A design life does
      not retire a satellite: one that is not replaced (as near the end of
      the mission, or if its replacement's launch fails) operates until it
      fails (by the wear-out of its life, see `FailureModel`).
    * A `sustained` constellation (such as of an operational program, whose
      mission is the period of a study) is replaced after the end of the
      mission as before it: the replacements needed after the end are
      produced (their production begun before the end, or within the
      development years of their type after it, for the development of a
      later block of production, see `SatelliteCost.block_size`), though
      not launched in the mission, and its costs are those incurred by the
      end (see `CostModel.estimate`), which count the units in production
      at the end by the share produced.

    A schedule that is itself a decision (such as the launch cadence) is a
    design variable, with the schedule made for each design (such as with
    `dataclasses.replace`).

    Args:
        years (float): The duration of the mission, from the first launch.
        design_life (float | Mapping | None): The design life of the
            satellites (of each type), or `None` if they last the mission (or
            fail, see `Deployment.simulate`).
        development_years (float | Mapping): The duration of development of
            each type of satellite, before production.
        production_rate (float | Mapping | None): The satellites of each type
            produced a year, or `None` for production that takes no time.
        lot_years (float | Mapping | None): The time to produce each lot of
            satellites (of each type), whatever its number, in place of a
            line at a rate, or `None` for a line.
        launch_interval (float): The least time between launches.
        launch_capacity (int | None): The most satellites of a launch, if
            limited.
        planes_per_launch (int | None): The most planes whose satellites a
            launch carries (1, the default, for launches of one plane), or
            `None` for any number.
        launch_mass_capacity (float | Callable | None): The most mass (kg) of
            a launch, if limited (which requires the masses of the
            satellites): a value, or a function of the index and values of a
            plane (see `Plane`, as for `order`), such as for planes at
            different inclinations, to which a launcher lifts different
            masses.
        order (Callable | None): A function of the index and values of a
            plane (`None` for the planes of a Walker layout) that gives the
            key by which its type's planes are produced and launched, if
            not in the order of the layouts.
        sustained (bool): Whether the constellation is replaced after the
            end of the mission, whose costs are then those incurred by the
            end.
    """

    years: float = 1.0
    design_life: float | Mapping[Any, float] | None = None
    development_years: float | Mapping[Any, float] = 0.0
    production_rate: float | Mapping[Any, float] | None = None
    lot_years: float | Mapping[Any, float] | None = None
    launch_interval: float = 0.0
    launch_capacity: int | None = None
    launch_mass_capacity: float | Callable[[int, Any], float] | None = None
    order: Callable[[int, Any], Any] | None = None
    sustained: bool = False
    planes_per_launch: int | None = 1

    def __post_init__(self):
        if self.years <= 0:
            raise ValueError("years must be positive")
        if any(
            life is not None and life <= 0 for life in per_type_values(self.design_life)
        ):
            raise ValueError("design_life must be positive")
        if self.launch_interval < 0:
            raise ValueError("launch_interval must not be negative")
        if self.launch_capacity is not None and self.launch_capacity < 1:
            raise ValueError("launch_capacity must be at least 1")
        if self.planes_per_launch is not None and self.planes_per_launch < 1:
            raise ValueError("planes_per_launch must be at least 1")
        if any(
            rate is not None and rate <= 0
            for rate in per_type_values(self.production_rate)
        ):
            raise ValueError("production_rate must be positive")
        if any(years < 0 for years in per_type_values(self.development_years)):
            raise ValueError("development_years must not be negative")
        if self.lot_years is not None:
            if self.production_rate is not None:
                raise ValueError("give production_rate or lot_years, not both")
            if any(years < 0 for years in per_type_values(self.lot_years)):
                raise ValueError("lot_years must not be negative")

    def launches_of(
        self,
        satellites: int,
        mass: float | None = None,
        plane: tuple[int, Any] | None = None,
    ) -> int:
        """
        Gets the launches of a plane of satellites: as few as carry them (by
        the capacity of launches in number and in mass, at least one).

        Args:
            satellites (int): The number of satellites.
            mass (float | None): The mass (kg) of each satellite.
            plane (tuple[int, Any] | None): The index and values of the plane,
                for a capacity in mass that is a function of the plane.

        Returns:
            int: the number of launches
        """
        return len(_split(self, satellites, mass, plane))

    def plan(
        self,
        layout: Any,
        *,
        kind: Any = None,
        policy: RestorationPolicy | None = None,
        masses: float | Mapping[Any, float] | None = None,
        stages: Sequence[Stage] = (),
        capability: Capability | None = None,
        transfers: MissionTransfers | None = None,
        propellant: PropellantSupply | None = None,
    ) -> Deployment:
        """
        Plans the deployment of a constellation: the layout (or layouts) of
        its satellites, of one type (`kind`), or a mapping of types to
        layouts (such as the shells of a mixed constellation), with the
        policy that restores the failures of its satellites (see
        `Deployment.simulate`): its spares in orbit in each plane are
        produced and launched with the plane, and wait in orbit to take the
        place of failed satellites, and its spares on the ground are
        produced after the planes (see `RestorationPolicy`). The planes of
        `stages` are deployed only if (and when) their rules decide to, in a
        simulation of the mission (see `Stage` and `Deployment.simulate`), and
        the others as planned; their rules may read the `capability` of the
        satellites operating at their decisions (see `Decision.capability`).

        With `transfers`, the satellites of the `capability` drift to their
        places from the injection orbits of their launches, or later between
        places, over times computed from their orbits at the dates of the
        mission, whose first launch is at the start of the period of the
        capability (or the epoch of the first satellite, without one).

        Args:
            layout (Any): The layout (or layouts) of the satellites, or a
                mapping of types of satellites to layouts.
            kind (Any): The type of the satellites of a layout.
            policy (RestorationPolicy | None): The policy for failed
                satellites, and its spares, or `None` to restore them by
                producing new ones (see `RestorationPolicy`, and `MissionPlan`,
                which plans the deployment of each design with its policy).
            masses (float | Mapping | None): The mass (kg) of the satellites
                (of each type), for a launch capacity in mass (and the price
                of launches by mass, see `CostModel.estimate`).
            stages (Sequence[Stage]): The stages deployed later, if their
                rules decide to.
            capability (Capability | None): The capability of the
                satellites, in the order of the planes, if any.
            transfers (MissionTransfers | None): The transfers of the satellites
                between orbits, if any.
            propellant (PropellantSupply | None): The propellant of the satellites,
                with all of its values, if it limits their lives.

        Returns:
            Deployment: the deployment

        Raises:
            ValueError: if a plane is in several stages or is not a plane of
                the layouts, if no satellites are planned, if the spares of
                the policy lack a type of the layouts, if transfers or
                respacings lack the satellites, windows, or delta-v that they
                need, if satellites to respace are not evenly spaced, if no satellites
                have the critical instruments of the policy, if their propellant lacks a
                value or a type of the layouts, if satellites are only to be refueled in
                orbit and do not run out, or if the
                parking orbits of the policy lack the satellites of a capability, or
                planes of one inclination and near-circular orbits for each type.
            Infeasible: if a satellite exceeds the mass capacity of a launch
                (also a `ValueError`), or cannot reach its place, or move
                along its plane as a spare or to respace it, if an order of spares
                exceeds a launch, if parking orbits do not drift, if a servicer cannot
                travel between the planes, or if the propellant
                of a satellite is used up once it is in its place.
        """
        policy = RestorationPolicy() if policy is None else policy
        stages = tuple(stages)
        staged = {plane for stage in stages for plane in stage.planes}
        if len(staged) != sum(len(stage.planes) for stage in stages):
            raise ValueError("a plane is in several stages")
        check_transfers(transfers, policy, stages, capability)
        deployment = Deployment(
            schedule=self,
            stages=stages,
            policy=policy,
            capability=capability,
            transfers=transfers,
            propellant=propellant,
        )
        fleets = _get_fleets(layout, kind)
        produced = self._add_planes(deployment, fleets, staged, masses)
        _check_stages(stages, deployment.planes)
        if not produced:
            raise ValueError("a deployment requires satellites (that are not staged)")
        if transfers is not None:
            _plan_transfers(deployment)
        deployment.check_instruments()
        if propellant is not None:
            check_propellant(propellant, fleets, policy, transfers)
        if policy.servicing is not None:
            _plan_servicing(deployment)
        if policy.respacings > 0:
            deployment.spacing = PlaneSpacing(
                policy, deployment.planes, capability, deployment.planner
            )
        # each type's planes produced on its line from the end of its development
        manifest = _Manifest(deployment, deployment.production)
        if policy.resupply is not None:
            _plan_resupply(deployment, manifest)
        deployment.launches.extend(manifest.deploy(produced, 0.0))
        deployment.upcoming.extend(manifest.upcoming)
        deployment.production.sort(key=lambda batch: batch.begin)
        deployment.launches.sort(key=lambda launch: (launch.time, launch.plane))
        if transfers is not None and transfers.observe:
            _check_windows(deployment)
        return deployment

    def _add_planes(
        self,
        deployment: Deployment,
        fleets: Mapping[Any, Any],
        staged: set[int],
        masses: float | Mapping[Any, float] | None,
    ) -> list[int]:
        """
        Adds the types of satellite to a deployment, from their layouts, with their
        planes and spares: returns the planes that are produced first, as they are not
        staged, in their order.
        """
        policy = deployment.policy
        produced: list[int] = []
        for name, item in fleets.items():
            developed = float(per_type(self.development_years, name, "development"))
            spares = policy.orbit_spares_of(name)
            policy.ground_spares_of(name)  # (raises if it lacks the type)
            deployment.development[name] = developed
            deployment.masses[name] = (
                None if masses is None else per_type(masses, name, "mass")
            )
            listed = []
            for plane in layout_of(item).planes():
                index = len(deployment.planes)
                deployment.planes.append(
                    PlannedPlane(
                        name, plane.satellites, spares if plane.satellites > 0 else 0
                    )
                )
                deployment.plane_values.append(plane.values)
                if plane.satellites > 0 and index not in staged:
                    listed.append((index, plane))
            if self.order is not None:
                listed.sort(key=lambda item: self.order(item[0], item[1].values))
            produced.extend(index for index, _ in listed)
        return produced
