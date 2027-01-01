"""
The discrete-event simulation of missions (see `Deployment.simulate`): the
deployment of a constellation with the failures of its satellites and
launches, the restoration of failed satellites by its policy, and the
decisions of the rules of its stages, into the history of the mission (see
`MissionHistory`); and the samplers of many histories of a replicate,
independent or stratified (see `Deployment.simulate_many`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import heapq
import itertools
import math
from collections import deque
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field, replace
from functools import partial
from typing import TYPE_CHECKING, Any, Literal, get_args

import numpy as np

from .delays import Delay
from .events import _TOLERANCE, Launch, _Manifest
from .failures import _BELOW_ONE, FailureModel
from .propellant import PropellantSupply
from .resupply import Stocks
from .servicing import Servicers
from .storage import Storage, StoredSpare
from .mission import (
    Arrival,
    Decision,
    Failure,
    Impairment,
    MissionHistory,
    Move,
    Respacing,
    Restoration,
)

if TYPE_CHECKING:
    from .deployment import Deployment


@dataclass
class _Craft:  # pylint: disable=too-many-instance-attributes
    """
    A satellite from its launch, wherever it is: when it would fail, run out of
    propellant (see `PropellantSupply`), and have lost all of its instruments, and
    when each of those that it loses fails, in order. Also the instruments known to
    have failed, the delta-v of its moves, and the times that it moved along its plane
    (see `RestorationPolicy.respacings`). If it replaced one before that ran out of
    propellant, also when that would have, and if it is a planned replacement on its
    way, its key in those planned (see `_Simulation.replaced`).

    Of one that may be serviced (see `Servicers`): since when it uses the propellant
    that it has, the times that it was serviced, the number of its random numbers, when
    it was last known to need a repair that is drawn, whether it cannot be repaired, the
    service that it awaits, since when it does not age (waiting to operate again), and
    whether it is as good as new once it does, or has the propellant that it had left (as
    one that was not needed, and becomes a spare, see `Storage`).
    """

    kind: Any
    launched: float
    fails: float = math.inf
    empty: float = math.inf
    blind: float = math.inf
    instruments: tuple[tuple[float, str], ...] = ()
    known: set[str] = field(default_factory=set)
    spent: float = 0.0
    moves: int = 0
    after: float = -math.inf
    planned: tuple[tuple[int, int], int] | None = None
    filled: float = 0.0
    services: int = 0
    faults: int = 0
    drawn: float | None = None
    refused: bool = False
    visit: Any = None
    paused: float = 0.0
    renewed: bool = False
    unfilled: bool = False

    @property
    def ends(self) -> float:
        """float: When it stops operating."""
        return min(self.fails, self.empty, self.blind)

    @property
    def cause(self) -> str:
        """str: Why it stops operating (see `Failure.cause`)."""
        if self.fails == self.ends:
            return "life"
        return "propellant" if self.empty == self.ends else "instruments"


@dataclass
class _Slot:  # pylint: disable=too-many-instance-attributes
    """
    The state of a position of a plane: the generation of its satellite,
    when it began to operate (or `None`), when it failed, whether it awaits
    restoration, the generation of the last satellite launched to it, and the
    restorations on their way to it (see `MissionTransfers`). Also its satellite,
    the index in the history of its stay away from its place, if any (see
    `RestorationPolicy.respacings`), those of the failures of its instruments, when it
    was found to need a replacement while it operates (kept until it is replaced, also
    once it fails), and when it lost a critical instrument, if that is why. Also whether
    that replacement is ordered or on its way, for which the satellite is not serviced
    any longer, and the time at which a restoration is requested, if one is since a
    satellite last took the position.
    """

    generation: int = -1
    latest: int = -1
    coming: int = 0
    up: float | None = None
    down: float | None = None
    pending: bool = False
    craft: _Craft | None = None
    away: int | None = None
    lost: list[int] = field(default_factory=list)
    worn: float | None = None
    impaired: float | None = None
    relieved: bool = False
    requested: float | None = None

    @property
    def is_open(self) -> bool:
        """bool: Whether a restoration takes the position: its satellite failed, or
        needs a replacement."""
        return self.up is None or self.worn is not None

    @property
    def spared(self) -> float:
        """float: When the satellite that operates would run out of propellant, if it
        is to be replaced before only as that is foreseen."""
        foreseen = self.up is not None and self.worn is not None
        return self.craft.empty if foreseen and self.impaired is None else -math.inf

    def needed(self, time: float) -> float:
        """Gets since when a satellite that is restored at a time was needed: the
        failure of the former, or of its critical instrument, or if it still
        operates, then."""
        since = [self.impaired, self.down if self.up is None else None]
        return min((value for value in since if value is not None), default=time)


@dataclass
class _Booking:  # pylint: disable=too-many-instance-attributes
    """
    A launch of restorations or spares, open to more until it flies: at its time,
    or in its turn if it waits (see `_Simulation._clear`), late by the time since
    that for which it was first booked. It is of a plane, or to a parking orbit (of
    spares for the planes of the type, see `Stocks`), or to one that types share (the
    first of its stocks), with the spares of each type by the index of its stock.
    """

    time: float
    plane: int
    kind: Any
    items: list = field(default_factory=list)
    order: int = 0
    booked: float = 0.0
    turn: int | None = None
    parking: int | None = None
    loads: dict[int, int] | None = None


class _Draws:
    """
    The random numbers of the failures of a history: uniform numbers of each
    draw (by its key), of a sampler of the histories of a replicate (such as
    `_Sampler`) or from the seed of the history, from which the lives of
    satellites and the failures of launches are drawn, stressed (with their
    likelihood ratio) or not.
    """

    def __init__(
        self,
        seed: int | Sequence[int] | None,
        uniforms: Callable[[tuple, int], np.ndarray] | None = None,
        stress: float = 1.0,
        launch_stress: float = 1.0,
    ):
        self.seed, self.stress, self.launch_stress = seed, stress, launch_stress
        self.uniforms = self._from_seed if uniforms is None else uniforms
        self.log_weight = 0.0

    def _from_seed(self, key: tuple, dimensions: int) -> np.ndarray:
        """The uniform numbers of a draw, from the seed and its key."""
        seed = list(self.seed) if isinstance(self.seed, Sequence) else [self.seed]
        return np.random.default_rng([*seed, *key]).random(dimensions)

    @property
    def weight(self) -> float:
        """float: The likelihood ratio of the draws (1 without stress)."""
        return math.exp(self.log_weight)

    def life(self, life: Any, key: tuple, remaining: float) -> float:
        """
        Draws a life (years, infinite without a seed or a life), stressed
        over the time remaining in the mission, if the draws are.
        """
        if self.seed is None or life is None:
            return math.inf
        uniform = self.uniforms(key, life.dimensions)
        if self.stress == 1.0:
            return life.from_uniform(uniform)
        value, log_ratio = life.stressed(uniform, self.stress, remaining)
        self.log_weight += log_ratio
        return value

    def delay(self, delay: float | Delay, key: tuple) -> float:
        """Draws a delay (years), none without a seed, and never stressed."""
        if self.seed is None:
            return 0.0
        if isinstance(delay, Delay):
            return delay.from_uniform(float(self.uniforms(key, 1)[0]))
        return float(delay)

    def launch_fails(self, probability: float, key: tuple) -> bool:
        """Draws whether a launch fails (stressed, if the draws are)."""
        if self.seed is None or probability == 0:
            return False
        uniform = self.uniforms(key, 1)[0]
        if self.launch_stress == 1.0:
            return bool(uniform < probability)
        stressed = min(probability * self.launch_stress, 0.5)
        failed = bool(uniform < stressed)
        ratio = probability / stressed if failed else (1 - probability) / (1 - stressed)
        self.log_weight += math.log(ratio)
        return failed


class _Sampler:
    """
    The uniform numbers of the failures of a history of a replicate,
    stratified over the histories of the replicate (see
    `Deployment.simulate_many`): a Latin hypercube in which, for each draw
    (each life and launch), history `k` of `K` takes a uniform number in its
    stratum of a permutation of the `K` strata of [0, 1). Each draw is keyed
    by its key, so that the same draw of the same history of a replicate
    takes the same number in every design (common random numbers).

    The permutations of a draw are the same for every history of the
    replicate, so the samplers of its histories share them in `orders` (by
    the key and dimensions of the draw), computing each once rather than once
    for each history.
    """

    def __init__(
        self,
        seed: int,
        index: int,
        histories: int,
        orders: dict[tuple, list[np.ndarray]] | None = None,
    ):
        self.seed, self.index, self.histories = seed, index, histories
        self.orders = {} if orders is None else orders

    def __call__(self, key: tuple, dimensions: int) -> np.ndarray:
        orders = self.orders.get((key, dimensions))
        if orders is None:
            strata = np.random.default_rng([self.seed, 1, self.histories, *key])
            orders = [strata.permutation(self.histories) for _ in range(dimensions)]
            self.orders[key, dimensions] = orders
        jitter = np.random.default_rng([self.seed, 2, self.index, *key])
        strata = np.array([order[self.index] for order in orders])
        numbers = (strata + jitter.random(dimensions)) / self.histories
        return np.minimum(numbers, _BELOW_ONE)


Sampling = Literal["random", "stratified"]
"""The sampling of the histories of a deployment (see
`Deployment.simulate_many`)."""

_SAMPLINGS = get_args(Sampling)
"""The samplings of the failures of histories (see `Deployment.simulate_many`)."""


def _check_sampling(
    histories: int,
    sampling: Sampling,
    stress: float,
    launch_stress: float | None = None,
) -> None:
    """
    Checks the sampling of histories (see `Deployment.simulate_many`),
    raising a `ValueError` if the histories are fewer than 1, the sampling is
    unknown, or a stress is not positive.
    """
    if histories < 1:
        raise ValueError("histories must be at least 1")
    if sampling not in _SAMPLINGS:
        raise ValueError(f"sampling must be one of {_SAMPLINGS}, not {sampling!r}")
    if stress <= 0 or (launch_stress is not None and launch_stress <= 0):
        raise ValueError("stress must be positive")


class _Simulation:
    """
    A discrete-event simulation of a mission (see `Deployment.simulate`),
    with the policy of its deployment.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(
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
        # the scenario of the processes the rules read, or the times at which
        # the stages are deployed (decided before, see Deployment.planned_scenarios)
        self.scenario, self.fixed = scenario, fixed
        self.policy = deployment.policy
        self.draws = _Draws(seed, uniforms, stress, launch_stress)
        self.begin, self.end = deployment.begin, deployment.end
        self.history = MissionHistory(
            deployment, production=list(deployment.production)
        )
        self.events: list = []
        self.counter = itertools.count()
        self.slots = {
            (plane, position): _Slot()
            for plane, (_, built, _) in enumerate(deployment.planes)
            for position in range(built)
        }
        self.spares = dict.fromkeys(range(len(deployment.planes)), 0)
        self.spares_since: dict[int, float] = {}
        self.ground: dict[Any, int] = {}
        # the production lines and the launches booked, after the plan's
        late = seed is not None and model.delays_production
        self.manifest = _Manifest.resume(
            deployment,
            self.history.production,
            self._production_delay if late else None,
        )
        self.batches: dict[Any, int] = {}
        # whether launches may fly later than booked (see `_clear`), those whose
        # delay is drawn, the time until which launches stand down, that of the last
        # flown, and those that wait for these, of which the first flies at the
        # release, and the number of those that waited before
        self.holds = seed is not None and model.holds_launches
        self.delayed: set[tuple] = set()
        self.grounded = self.flown = self.release = -math.inf
        self.waiting: deque[tuple[str, Any]] = deque()
        self.waited = 0
        # the positions whose first satellite is late, but is to fly
        self.awaited: set[tuple[int, int]] = set()
        self.open: dict[int, list[_Booking]] = {}
        self.launches_of_plane: dict[int, int] = {}
        # the planes retired by reconfigurations, and the positions their
        # satellites moved to (see `Stage.reconfigure`)
        self.retired: set[int] = set()
        self.claimed: set[int] = set()  # those of the stages decided
        self.moving_years: dict[tuple[int, int], float | None] = {}
        # the positions that stages decided fill by moving satellites, and those
        # from which they are moved
        self.filled: set[tuple[int, int]] = set()
        self.origins: dict[tuple[int, int], tuple[int, int]] = {}
        # the transfer of each satellite that operates on the way to its place (its
        # index in the history)
        self.drifting: dict[tuple[int, int], int] = {}
        # whether satellites operate from their launch, on the way to their places
        self.observe = deployment.transfers is not None and deployment.transfers.observe
        # the planes of the stages deployed together, by decision and start
        self.together: dict[tuple[float, float], list[int]] = {}
        self.decided: dict[int, float] = {}
        # the last time at which a failure is known, by stage decided then
        self.alerted: dict[int, float] = {}
        # the shifts to which the satellites of each plane are moving, by position
        self.spacing = deployment.spacing
        self.respacing: dict[int, dict[int, float]] = {}
        # the spares ordered by reorder points, if the policy has any
        self.stocks = None if self.policy.resupply is None else Stocks(self)
        # the servicers of its satellites, if the policy has any
        self.services = None if self.policy.servicing is None else Servicers(self)
        # the spares in orbit, if they age
        self.storage: Storage | None = None
        if seed is not None and model.ages_spares:
            self.storage = Storage(self)
            self.history.spare_failures = []
        # the propellant of the satellites, if it limits their lives, and the factor of
        # its use in this history
        self.propellant: PropellantSupply | None = deployment.propellant
        self.factor = 1.0
        if seed is not None and self.propellant is not None and self.propellant.spread:
            self.factor = self.propellant.factor(float(self.draws.uniforms((5,), 1)[0]))
        # the instruments of each position that may fail, and the number of all
        self.carried: dict[tuple[int, int], tuple[str, ...]] = {}
        self.numbers: dict[tuple[int, int], int] = {}
        if seed is not None and model.loses_instruments:
            self.carried, self.numbers = self._get_instruments()
            self.history.instruments = dict(self.carried)
        # whether satellites that run out of propellant are replaced before, and when
        # the planned replacements of each position that are not there yet arrive, by
        # generation
        self.anticipates = (
            self.propellant is not None and self.policy.anticipation_years > 0
        )
        self.replaced: dict[tuple[int, int], dict[int, float]] = {}

    # --- randomness

    def _get_instruments(self) -> tuple[dict, dict]:
        """Gets the instruments of each position that may fail, and the number of
        all of its instruments (see `FailureModel.instruments`)."""
        lives = self.model.instruments
        failing = {name for name, life in lives.items() if life is not None}
        names = self.deployment.instrument_names()
        if names is None:
            # (of satellites that are not given, each carries those of the model)
            names = dict.fromkeys(self.slots, tuple(lives))
        known = {name for items in names.values() for name in items}
        if set(lives) - known:
            raise ValueError(
                f"no satellites have instruments named {sorted(set(lives) - known)}"
            )
        return (
            {
                place: tuple(name for name in items if name in failing)
                for place, items in names.items()
            },
            {place: len(items) for place, items in names.items()},
        )

    def _life(
        self, plane: int, position: int, generation: int, start: float = 0.0
    ) -> float:
        if self.draws.seed is None:
            return math.inf  # nothing fails without a seed
        life = self.model.life_of(self.deployment.planes[plane].kind)
        key = (0, plane, position, generation)
        return self.draws.life(life, key, self.end - start)

    def _launch(
        self,
        time: float,
        plane: int,
        position: int,
        generation: int,
        spare: StoredSpare | None = None,
    ) -> _Craft:
        """Launches a satellite (or starts to operate a spare, which did not age
        before, or is given), drawing its life and those of its instruments."""
        aged = 0.0 if spare is None else spare.age(time)
        craft = _Craft(self.deployment.planes[plane].kind, time - aged, filled=time)
        if spare is None:
            craft.fails = time + self._life(plane, position, generation, time)
        else:
            craft.fails = time + spare.rest(time)
        carried = self.carried.get((plane, position), ())
        if carried:
            key = (plane, position, generation)
            lives = self.model.instruments
            order = {name: index for index, name in enumerate(lives)}
            drawn = (
                {
                    name: self.draws.life(
                        lives[name], (6, *key, order[name]), self.end - time
                    )
                    for name in carried
                }
                if spare is None
                else spare.lives
            )
            times = [(time - aged + drawn[name], name) for name in carried]
            craft.instruments = tuple(sorted(times))
            if len(times) == self.numbers[plane, position]:
                craft.blind = craft.instruments[-1][0]
        self._spend(time, craft, 0.0)
        return craft

    def _spend(self, time: float, craft: _Craft, delta_v: float) -> None:
        """A satellite moves by a delta-v, for which it runs out of propellant
        sooner, if its propellant limits its life."""
        if self.propellant is not None:
            craft.spent += delta_v
            craft.empty = max(self._empties(craft), time)

    def _empties(self, craft: _Craft, delta_v: float = 0.0) -> float:
        """When a satellite runs out of propellant, if it also moves by a delta-v."""
        # (whose use is by the time after the first launch)
        return self.begin + self.propellant.until(
            craft.kind, craft.filled - self.begin, craft.spent + delta_v, self.factor
        )

    def _launch_fails(self, *key: int) -> bool:
        return self.draws.launch_fails(self.model.launch, (1, *key))

    def _production_delay(self, kind: Any) -> float:
        """Draws how late the next batch of a type of satellite is produced."""
        order = self.batches.get(kind, 0)
        self.batches[kind] = order + 1
        line = list(self.deployment.development).index(kind)
        delay = self.model.production_delay_of(kind)
        return self.draws.delay(delay, (3, line, order))

    # --- launches that are late

    def _clear(self, time: float, key: tuple, event: str, item: Any) -> bool:
        """
        Gets whether a launch due at a time flies then, or else has it fly later:
        after its delay, if any (drawn once, by its key), and then in its turn after
        those that wait already, if launches stand down after a failure, or if the
        launch before it flew less than the interval before.
        """
        if not self.holds:
            return True
        if key not in self.delayed:
            self.delayed.add(key)
            launch = item if event == "booking" else item[0]
            delay = self.model.launch_delay_of(launch.kind)
            later = time + self.draws.delay(delay, (2, *key))
            if later > time + _TOLERANCE:
                self.manifest.rebook(time, later)
                self._postpone(event, item, later)
                if event == "planned":
                    self._reschedule(time, item, later)
                self._push(later, event, item, rank=-1)
                return False
        ready = self._next_flight()
        if not self.waiting and ready <= time + _TOLERANCE:
            self.flown = time
            return True
        self.manifest.rebook(time, None)
        self._postpone(event, item, None)
        self.waiting.append((event, item))
        if len(self.waiting) == 1:
            self.release = max(time, ready)
            self._push(self.release, "release", rank=-1)
        self._hold()
        self._reschedule_waiting(time)
        return False

    def _postpone(self, event: str, item: Any, later: float | None) -> None:
        """A launch flies at a later time, or in its turn (`None`)."""
        if event == "booking":
            if later is None:
                item.turn = self.waited + len(self.waiting)
            else:
                item.time = later
        elif later is None or later < self.end:
            self.awaited.update(
                place
                for launch in item
                if launch.purpose == "deployment"
                for place in launch.places
            )

    def _next_flight(self) -> float:
        """The earliest time at which a launch may fly after those flown."""
        interval = self.deployment.schedule.launch_interval
        return max(self.grounded, self.flown + interval)

    def _hold(self) -> None:
        """Launches are booked after those that wait, which fly before them."""
        interval = self.deployment.schedule.launch_interval
        self.manifest.grounded = (
            self.release + len(self.waiting) * interval
            if self.waiting
            else self.grounded
        )

    def _on_release(self, time: float) -> None:
        """The launch that waited the longest flies, and the next one after it."""
        flies = False
        while self.waiting and not flies:
            event, item = self.waiting.popleft()
            self.waited += 1
            flies = getattr(self, f"_fly_{event}")(time, item)
        if flies:
            self.flown = time
            self.manifest.rebook(None, time)
        if self.waiting:
            self.release = self._next_flight()
            self._push(self.release, "release", rank=-1)
        self._hold()
        self._reschedule_waiting(time)

    def _reschedule_waiting(self, time: float) -> None:
        """The launches that wait are to fly in turn from the release."""
        interval = self.deployment.schedule.launch_interval
        for index, (event, item) in enumerate(self.waiting if self.anticipates else ()):
            if event == "planned":
                self._reschedule(time, item, self.release + index * interval)

    def _reschedule(
        self, time: float, launches: Sequence[Launch], flight: float
    ) -> None:
        """The planned replacements of a launch are to fly at another time."""
        for launch in launches:
            if launch.purpose == "replacement":
                for place, arrival in zip(launch.places, launch.arrivals):
                    key = (place, launch.generation)
                    self._expect_planned(time, key, arrival + flight - launch.time)

    def _expect_planned(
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
        target = self._target(*place)
        if target is not None:
            self._foresee(time, *target)

    def _stand_down(self, time: float, key: tuple) -> None:
        """No launch flies for a time after one that failed (drawn by its key)."""
        if self.holds:
            years = self.draws.delay(self.model.stand_down_years, (4, *key))
            self.grounded = max(self.grounded, time + years)
            self._hold()

    # --- events

    def _push(self, time: float, event: str, *payload: Any, rank: int = 0) -> None:
        # (satellites move along their planes after all else at a time, such as the
        # restoration of the one that failed, and launches that are late fly before
        # those booked for the time)
        order = (time, 1 if event == "respace" else rank, next(self.counter))
        heapq.heappush(self.events, (order, event, payload))

    def run(self) -> MissionHistory:
        """Runs the simulation, returning the history of the mission."""
        # pylint: disable=too-many-branches
        for kind in self.deployment.development:
            count = self.policy.ground_spares_of(kind)
            if count > 0:
                ready = self.manifest.produce(0.0, kind, count, "spare")
                self.ground.setdefault(kind, 0)
                self._push(ready, "stock", kind, count)
        self._plan(self.deployment.launches)
        for index, stage in enumerate(self.deployment.stages):
            if self.fixed is not None:
                if self.fixed[index] is not None:
                    self._push(self.fixed[index], "decide", index)
                continue
            for time in stage.times:
                self._push(self.deployment.begin + time, "decide", index)
        steps = 0
        while self.events:
            if self.events[0][0][0] >= self.end:
                break
            (time, *_), event, payload = heapq.heappop(self.events)
            steps += 1
            if steps > 1_000_000:
                raise RuntimeError("the simulation does not progress")
            getattr(self, f"_on_{event}")(time, *payload)
        for (plane, position), slot in self.slots.items():
            if slot.up is not None:
                self._close(plane, position, self.end)
        for plane, since in self.spares_since.items():
            if self.spares[plane] > 0:
                self.history.parked.append((since, self.end, self.spares[plane]))
        if self.stocks is not None:
            self.stocks.finish()
        late = [(event, payload[0]) for _, event, payload in self.events if payload]
        for event, item in [*self.waiting, *late]:
            if event == "planned":
                self.history.unflown.extend(l for l in item if l.time < self.end)
        self.history.weight = self.draws.weight
        self.history.decided = [
            self.decided.get(index) for index in range(len(self.deployment.stages))
        ]
        self.history.production.sort(key=lambda batch: batch.begin)
        self.history.launches.sort(key=lambda launch: (launch.time, launch.plane))
        return self.history

    def _plan(self, launches: Sequence[Launch], start: float = 0.0) -> None:
        """Plans launches (the records of a shared vehicle as one), whose production may
        start at a time."""
        vehicles: dict[Any, list[Launch]] = {}
        for index, launch in enumerate(launches):
            key = (launch.vehicle, index if launch.vehicle is None else None)
            vehicles.setdefault(key, []).append(launch)
        for items in vehicles.values():
            self._push(items[0].time, "planned", tuple(items))
        # (also those due after the end, of a sustained constellation)
        upcoming, self.manifest.upcoming = self.manifest.upcoming, []
        for launch in [*launches, *upcoming] if self.anticipates else ():
            if launch.purpose == "replacement":
                for place, arrival in zip(launch.places, launch.arrivals):
                    self.replaced.setdefault(place, {})[launch.generation] = arrival
        if self.stocks is not None:
            self.stocks.expect(launches, start)

    def _on_stock(self, time: float, kind: Any, count: int) -> None:
        del time
        self.ground[kind] = self.ground.get(kind, 0) + count

    def _on_planned(self, time: float, launches: tuple[Launch, ...]) -> None:
        if not self._is_needed(launches):
            self.manifest.rebook(time, None)
            self._cancel(launches)
        elif self._clear(time, self._key(launches), "planned", launches):
            self._fly_planned(time, launches)

    def _key(self, launches: Sequence[Launch]) -> tuple:
        """The key of the draws of a planned launch: of its first satellite."""
        return 0, launches[0].plane, launches[0].first, launches[0].generation

    def _is_needed(self, launches: Sequence[Launch]) -> bool:
        """Whether a planned launch has a satellite with a place to go to, or a spare
        of a plane that is not retired."""
        return any(
            self._target(*place) is not None for l in launches for place in l.places
        )

    def _cancel(self, launches: Sequence[Launch]) -> None:
        """A planned launch to planes retired meanwhile does not fly."""
        self.history.unflown.extend(launches)

    def _fly_planned(self, time: float, launches: tuple[Launch, ...]) -> bool:
        """A planned launch flies (its records, if it is shared), unless none of its
        satellites has a place to go to."""
        if not self._is_needed(launches):
            self._cancel(launches)
            return False
        key = self._key(launches)
        late = time > launches[0].time
        if late:
            launches = tuple(
                replace(launch, time=time, late=time - launch.time)
                for launch in launches
            )
        if late or any(launch.plane in self.retired for launch in launches):
            launches = self._transfer(launches)
        failed = self._launch_fails(*key)
        if failed:
            self._stand_down(time, key)
        for launch in launches:
            self._carry(time, replace(launch, failed=failed))
        if failed:  # (also of spares or replacements alone)
            self._alert(time)
        return True

    def _carry(self, time: float, launch: Launch) -> None:
        """A planned launch carries satellites to their places."""
        # pylint: disable=too-many-branches
        self.history.launches.append(launch)
        built = self.deployment.planes[launch.plane].satellites
        replaces = launch.purpose != "deployment"
        spares: dict[float, int] = {}
        for index, (place, arrival) in enumerate(zip(launch.places, launch.arrivals)):
            self.awaited.discard(place)
            if place[1] >= built:
                # a spare in orbit of a deployment (planned replacements carry
                # none: spares in orbit do not age)
                spares[arrival] = spares.get(arrival, 0) + 1
                continue
            target = self._target(*place)
            if target is None:
                continue
            planned = (place, launch.generation) if replaces else None
            if planned is not None:
                self._expect_planned(time, planned, None if launch.failed else arrival)
            else:
                self._redirect(place, arrival)
            if launch.failed:
                if not replaces:
                    self._fail(time, *target, "launch")
            elif arrival > time and self.observe and not replaces:
                if self.slots[target].up is not None:
                    # (not needed, as its planned replacement is there already)
                    self._send_spares(time, arrival, target[0], 1)
                    continue
                # (operating on the way, in its transfer orbit)
                self._up(time, *target)
                self.drifting[target] = len(self.history.transfers)
                self.history.transfers.append(
                    Arrival(time, arrival, arrival, *target, launch.transfers[index])
                )
                if self.spacing is not None:
                    self._push(arrival, "respace", target[0])
            else:
                source = "replacement" if replaces else None
                self._send(time, arrival, *target, source, planned)
        if launch.plane in self.retired:
            return
        if not launch.failed:
            for arrival, count in spares.items():
                self._send_spares(time, arrival, launch.plane, count, ordered=True)
        elif spares and self.stocks is not None:
            self.stocks.lose(time, launch.plane, sum(spares.values()))

    def _redirect(self, place: tuple[int, int], arrival: float) -> None:
        """The first satellite of a position of a plane retired before its launch
        goes to those to which it would have moved."""
        following = self.history.moved_to.get(place)
        while place[0] in self.retired and following is not None:
            self.history.redirected.setdefault(following, arrival)
            place, following = following, self.history.moved_to.get(following)

    def _transfer(self, launches: Sequence[Launch]) -> tuple[Launch, ...]:
        """Plans the transfers of the satellites of a launch at its time (its
        records, if it is shared), if they have any, from the injection to their
        places, or of retired planes, those of the satellites moved from there (see
        `_target`)."""
        if not any(launch.transfers for launch in launches):
            return tuple(launches)
        places = [place for launch in launches for place in launch.places]
        targets = {place: self._target(*place) for place in places}
        flown = {place: to for place, to in targets.items() if to is not None}
        planned = self.deployment.planner.inject(
            flown.values(), launches[0].time - self.deployment.begin
        )
        transfers = dict(zip(flown, planned))
        return tuple(
            replace(
                launch,
                transfers=tuple(
                    transfers.get(place, transfer)
                    for place, transfer in zip(launch.places, launch.transfers)
                ),
            )
            for launch in launches
        )

    def _target(self, plane: int, position: int) -> tuple[int, int] | None:
        """
        Gets the position of the layout that a satellite launched to a position
        of a plane fills: that one, or of a retired plane, that of the satellite
        moved from it (in turn, by several reconfigurations), if any (see
        `_on_reconfigure`).
        """
        place: tuple[int, int] | None = (plane, position)
        while place is not None and place[0] in self.retired:
            place = self.history.moved_to.get(place)
        return place

    def _on_decide(self, time: float, index: int) -> None:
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
                self._push(time, "deploy", key)
            self.together.setdefault(key, []).extend(stage.planes)
            return
        self._deploy(time, stage)

    def _on_deploy(self, time: float, key: tuple[float, float]) -> None:
        del time
        planes = [p for p in self.together.pop(key) if p not in self.retired]
        self._plan(self.manifest.deploy(planes, key[1], self.end), key[1])

    def _on_fail(self, time: float, plane: int, position: int, generation: int) -> None:
        slot = self.slots[plane, position]
        if slot.generation != generation or slot.up is None:
            return  # a satellite replaced before it failed
        if time < slot.craft.ends - _TOLERANCE:
            return  # (refueled meanwhile)
        cause = slot.craft.cause
        if cause == "propellant":
            time = slot.craft.ends  # (see `_expect`)
        # (before it leaves its place, or its way there)
        serviced = self._is_serviced(time, plane, position) and not slot.relieved
        self._close(plane, position, time)
        if serviced:
            slot.craft.paused = time
            known = time + self.policy.detection_years
            self.services.fail((plane, position), slot.craft, cause, known)
        if plane in self.retired:  # (which only those on their way to it outlast)
            self._lose(time, plane, position, None, cause)
        else:
            self._fail(time, plane, position, cause)

    def _on_impair(
        self, time: float, plane: int, position: int, generation: int, name: str
    ) -> None:
        """An instrument of a satellite fails, if it still operates there."""
        slot = self.slots[plane, position]
        if slot.generation != generation or slot.up is None:
            return
        if time <= slot.craft.ends:  # (not as it runs out, see `_expect`)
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
                self._alert(time)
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
        if self._is_coming((plane, position)):
            self._relieve(plane, position)
        elif self.policy.restore and not slot.pending:
            self._request(time + after, plane, position)

    def _relieve(self, plane: int, position: int) -> None:
        """A replacement is ordered or on its way to a position: its satellite is not
        serviced any longer, if it was found to need one while it operated."""
        slot = self.slots[plane, position]
        if slot.worn is not None and self.services is not None:
            slot.relieved = True
            self.services.cancel(slot.craft)

    def _request(self, time: float, plane: int, position: int) -> None:
        """A restoration of a position is requested at a time, in place of any before
        that was not yet."""
        slot = self.slots[plane, position]
        slot.pending, slot.requested = True, time
        self._push(time, "request", plane, position)

    def _is_coming(self, place: tuple[int, int]) -> bool:
        """Whether a restoration is on its way to a position, or to one whose
        satellites are moved to it."""
        via: tuple[int, int] | None = place
        while via is not None:
            if self.slots[via].coming > 0:
                return True
            via = self.origins.get(via)
        return False

    def _fail(self, time: float, plane: int, position: int, cause: str) -> None:
        slot = self.slots[plane, position]
        slot.down = time
        self.history.failures.append(Failure(time, plane, position, cause))
        if self.policy.restore and not slot.pending:
            self._request(time + self.policy.detection_years, plane, position)
        if self.spacing is not None:
            self._push(time + self.policy.detection_years, "respace", plane)
        self._alert(time)

    def _alert(self, time: float) -> None:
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
                self._push(known, "decide", index)

    def _on_request(self, time: float, plane: int, position: int) -> None:
        slot = self.slots[plane, position]
        if slot.requested != time:
            return  # (restored or serviced meanwhile, and maybe requested again)
        if not slot.is_open or plane in self.retired:
            # restored by a planned replacement, or of a retired plane
            slot.pending = False
            return
        relieved, slot.relieved = slot.relieved, False
        if self._replace(time, plane, position):
            self._relieve(plane, position)
        elif relieved:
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
        if self.spares[plane] > 0:
            self.use_spare(time, plane, position)
            # (one that is serviced becomes a spare)
            if self.policy.replenish and not serviced:
                self._replenish(time, plane)
            return True
        if serviced:
            slot.pending = False  # (it returns to its place)
            arrives = False
        else:
            arrives = self._order_restoration(time, plane, position)
        if self.storage is not None:
            # (those that failed are known as the plane needs them, and are replaced
            # after its satellite is, which may share their production and launches)
            self.storage.discover(time, plane, None)
        return arrives

    def _order_restoration(self, time: float, plane: int, position: int) -> bool:
        """Restores a position by a satellite from the ground, or from production,
        returning whether it is to arrive."""
        kind = self.deployment.planes[plane].kind
        if self.ground.get(kind, 0) > 0:
            launched, operating = self._next_use(plane, time)
            arrives = operating < self.end or self.deployment.schedule.sustained
            if launched < self.end and not arrives:
                return False  # (it would arrive after the mission, as any other)
            self.ground[kind] -= 1
            self._book(plane, kind, time, ("slot", position, "ground"))
            if self.policy.replenish:
                ready = self._order(time, kind, "spare")
                if ready is not None:
                    self._push(ready, "stock", kind, 1)
            return arrives
        ready = self._order(time, kind, "restoration", plane)
        if ready is not None:
            self._book(plane, kind, ready, ("slot", position, "production"))
        return ready is not None

    def _replenish(self, time: float, plane: int) -> None:
        """Orders a spare of a plane in place of one that was used, or failed."""
        kind = self.deployment.planes[plane].kind
        ready = self._order(time, kind, "spare", plane)
        if ready is not None:
            self._book(plane, kind, ready, ("spare",))

    def _on_activate(
        self, time: float, plane: int, position: int, source: str, craft: Any
    ) -> None:
        slot = self.slots[plane, position]
        if plane in self.retired:
            return  # (of a retired plane)
        if not slot.is_open:
            self.store_spares(time, plane, [craft])  # not needed: back to waiting
            return
        self._restore(time, plane, position, source, craft)

    def _on_booking(self, time: float, booking: _Booking) -> None:
        # (open to more until it flies)
        key = (1, self._line(booking.plane, booking.parking), booking.order)
        if self._clear(time, key, "booking", booking):
            self._fly_booking(time, booking)

    def _fly_booking(self, time: float, booking: _Booking) -> bool:
        """A launch of restorations or spares flies."""
        line = self._line(booking.plane, booking.parking)
        key = (1, line, booking.order)
        self.open[line].remove(booking)
        failed = self._launch_fails(*key)
        if failed:
            self._stand_down(time, key)
        spare = all(item[0] == "spare" for item in booking.items)
        loads = booking.loads or {booking.parking: len(booking.items)}
        vehicle = next(self.manifest.vehicles) if len(loads) > 1 else None
        for parking, count in loads.items():
            to = booking if parking is None else self.deployment.parking[parking]
            self.history.launches.append(
                Launch(
                    time,
                    to.plane,
                    to.kind,
                    -1,
                    count,
                    purpose="spare" if spare else "restoration",
                    failed=failed,
                    vehicle=vehicle,
                    late=time - booking.booked,
                    parking=parking,
                )
            )
        if failed:
            self._alert(time)
        if booking.parking is not None:
            self.stocks.arrive_parking(time, loads, failed)
            return True
        if failed and self.stocks is not None:
            self.stocks.lose(time, booking.plane, len(booking.items))
        years = self._restoring_years(
            booking.plane,
            [0 if item[0] == "spare" else item[1] for item in booking.items],
        )
        for item, transfer in zip(booking.items, years):
            if booking.plane in self.retired:
                break  # (to a retired plane)
            if item[0] == "spare":
                if not failed:
                    self._send_spares(
                        time, time + transfer, booking.plane, 1, ordered=True
                    )
                continue
            _, position, source = item
            slot = self.slots[booking.plane, position]
            if failed:
                slot.pending = False
                self.history.failures.append(
                    Failure(time, booking.plane, position, "launch")
                )
                if self.policy.restore:
                    self._request(
                        time + max(self.policy.detection_years, 1e-6),
                        booking.plane,
                        position,
                    )
            else:
                self._send(time, time + transfer, booking.plane, position, source)
        return True

    def _missing(self, time: float, plane: int, position: int) -> bool:
        """Whether the satellite of a position is known to have failed."""
        slot = self.slots[plane, position]
        return (
            slot.up is None
            and slot.down is not None
            and slot.down + self.policy.detection_years <= time
        )

    def _in_place(self, time: float, plane: int) -> list[int]:
        """The positions of a plane whose satellites operate in the plane, not on
        the way to it."""
        positions = []
        for position in range(self.deployment.planes[plane].satellites):
            index = self.drifting.get((plane, position))
            if self.slots[plane, position].up is not None and (
                index is None or self.history.transfers[index].arrival <= time
            ):
                positions.append(position)
        return positions

    def _shift(self, plane: int, position: int) -> float:
        """The shift of a satellite from its place along its plane (degrees)."""
        index = self.slots[plane, position].away
        return 0.0 if index is None else self.history.respaced[index].shift

    def _on_respace(self, time: float, plane: int) -> None:
        """
        The satellites of a plane start to move to where they are evenly spaced
        without those known to have failed, if they are not there or on the way
        already and each that must move has the moves left (see
        `RestorationPolicy.respacings`), and the propellant for them (see
        `PropellantSupply`).
        They arrive together, after the time of the longest move: also from where
        those on the way were going, as they may be anywhere between.
        """
        if plane in self.retired:
            return
        built = range(self.deployment.planes[plane].satellites)
        targets = self.spacing.get_shifts(
            plane, [k for k in built if self._missing(time, plane, k)]
        )
        going = self.respacing.get(plane, {})
        longest, moving, to = 0.0, [], {}
        for position in self._in_place(time, plane):
            shift = self._shift(plane, position)
            heading = going.get(position, shift)
            to[position] = targets[position]
            if targets[position] != heading:
                # (and back again, if those that failed are to be restored)
                back = self.policy.restore and targets[position] != 0
                moving.append((position, 2 if back else 1))
            longest = max(
                longest, *(abs(targets[position] - value) for value in (shift, heading))
            )
        crafts = {k: self.slots[plane, k].craft for k, _ in moving}
        if not moving or any(
            crafts[k].moves + needed > self.policy.respacings for k, needed in moving
        ):
            return
        arrival = time + self.spacing.get_years(plane, longest)
        spends = self.propellant is not None and self.policy.respace_years is None
        if spends:
            delta_v = self.deployment.transfers.delta_v
            if any(self._empties(crafts[k], n * delta_v) <= arrival for k, n in moving):
                return
        for craft in crafts.values():
            craft.moves += 1
        self.history.respacings += len(moving)
        self.respacing[plane] = to
        self._push(arrival, "respaced", plane, to)
        for position, craft in crafts.items() if spends else ():
            self._spend(time, craft, delta_v)
            self._expect(time, plane, position)

    def _on_respaced(self, time: float, plane: int, targets: dict[int, float]) -> None:
        """The satellites of a plane arrive where they move, unless they were moved
        elsewhere meanwhile."""
        if self.respacing.get(plane) is not targets or plane in self.retired:
            return
        del self.respacing[plane]
        for position in self._in_place(time, plane):
            if position in targets:
                self._place(time, plane, position, targets[position])

    # --- actions

    def _place(self, time: float, plane: int, position: int, shift: float) -> None:
        """A satellite operates at a shift from its place along its plane."""
        slot = self.slots[plane, position]
        if shift == self._shift(plane, position):
            return
        self._leave(time, slot)
        if shift != 0:
            slot.away = len(self.history.respaced)
            self.history.respaced.append(
                Respacing(time, self.end, plane, position, shift)
            )

    def _leave(self, time: float, slot: _Slot) -> None:
        """A satellite no longer operates away from its place, if it did."""
        if slot.away is not None:
            item = self.history.respaced[slot.away]
            self.history.respaced[slot.away] = item._replace(end=time)
            slot.away = None

    def _restoring_years(self, plane: int, positions: Sequence[int]) -> list[float]:
        """The time in which each satellite of a launch of restorations reaches
        its position (none without transfers)."""
        planner = self.deployment.planner
        if planner is None:
            return [0.0] * len(positions)
        return planner.restore(plane, positions)

    def _next_generation(self, slot: _Slot) -> int:
        """Numbers the next satellite launched (or moved) to a position."""
        slot.latest += 1
        return slot.latest

    def _up(
        self,
        time: float,
        plane: int,
        position: int,
        delta_v: float = 0.0,
        after: float = -math.inf,
        serviced: _Craft | StoredSpare | None = None,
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
            craft = self._launch(time, plane, position, generation, spare)
            craft.services = 0 if serviced is None else serviced.services
        else:
            craft = self._resume(time, serviced)
        if delta_v > 0:
            self._spend(time, craft, delta_v)
        craft.after = after
        self._operate(time, plane, position, generation, craft)

    def _operate(
        self, time: float, plane: int, position: int, generation: int, craft: _Craft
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
                self._push(failed, "impair", plane, position, generation, name)
        self._expect(time, plane, position)
        if self.spacing is not None:
            self._push(time, "respace", plane)

    def _expect(self, time: float, plane: int, position: int) -> None:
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
            self._push(max(ends, time), "fail", plane, position, slot.generation)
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
            self._push(foreseen, "foresee", plane, position, slot.generation)

    def _send(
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
        its key, see `_expect_planned`), or a restoration (by its source, see
        `Restoration`).
        """
        slot = self.slots[plane, position]
        if arrival <= time and not slot.is_open and source != "replacement":
            self.store_spares(time, plane)  # not needed: a spare in orbit
            return
        generation = self._next_generation(slot)
        craft = self._launch(time, plane, position, generation)
        craft.planned = planned
        if arrival <= time:
            self._settle(time, plane, position, generation, craft, source)
            return
        if source not in (None, "replacement"):
            slot.coming += 1
        end = min(arrival, craft.ends, self.end)
        self.history.transits.append((time, end, 1))
        lost = craft.ends < arrival
        self._push(end, "settle", plane, position, generation, craft, source, lost)

    def _send_spares(
        self,
        time: float,
        arrival: float,
        plane: int,
        count: int,
        *,
        ordered: bool = False,
    ) -> None:
        """Launches spares to a plane, where they wait once they arrive: those ordered
        (or planned), or satellites that are not needed otherwise."""
        spares: list[Any] = [None] * count
        if arrival <= time:
            self._on_spares(time, plane, spares, ordered)
            return
        end = min(arrival, self.end)
        if self.storage is None:
            self.history.transits.append((time, end, count))
        else:
            spares = [
                self.storage.launch(time, arrival, plane, ordered) for _ in spares
            ]
            self._transit(time, end, spares)
        self._push(arrival, "spares", plane, spares, ordered)

    def _transit(self, time: float, end: float, spares: Sequence[Any]) -> None:
        """Spares that age are on the way, until they fail."""
        self.history.transits.extend(
            (time, min(end, spare.fails), 1) for spare in spares if spare.fails > time
        )

    def send_parked(
        self, time: float, arrival: float, parking: int, plane: int, count: int
    ) -> None:
        """Spares of a parking orbit go to a plane that ordered them."""
        end = min(arrival, self.end)
        if self.storage is None:
            spares: list[Any] = [None] * count
            self.history.transits.append((time, end, count))
        else:
            place = self._line(plane, parking)
            spares = self.storage.send(time, arrival, place, plane, count)
            self._transit(time, end, spares)
        self._push(arrival, "spares", plane, spares, True)

    def _on_spares(
        self, time: float, plane: int, spares: list[Any], ordered: bool
    ) -> None:
        """Spares arrive in a plane (that is not retired since): new ones, or those
        given, if they age, but for those known to have failed on the way."""
        if plane in self.retired:
            return
        if self.storage is not None and spares[0] is not None:
            spares = self.storage.receive(plane, spares)
        if ordered and self.stocks is not None:
            self.stocks.arrive(time, plane, spares)
        else:
            self.store_spares(time, plane, spares)

    # --- satellites serviced in orbit (see `Servicers`)

    def push_services(self, time: float, action: str, *payload: Any) -> None:
        """Schedules an action of the servicers."""
        self._push(time, "services", action, *payload)

    def _on_services(self, time: float, action: str, *payload: Any) -> None:
        """The servicers act."""
        getattr(self.services, action)(time, *payload)

    def return_serviced(
        self, time: float, plane: int, position: int, craft: _Craft, repaired: bool
    ) -> None:
        """A satellite is refueled, or repaired and as good as new: it goes on in its
        place, or is a spare of its plane if another took it."""
        slot = self.slots[plane, position]
        craft.renewed = repaired
        if slot.craft is not craft:
            self.store_spares(time, plane, [craft])
            return
        if slot.up is not None and not repaired:
            # (not foreseen to run out again before it would have, see `_foresee`)
            craft.after = craft.empty
            craft.filled, craft.spent, craft.moves = time, 0.0, 0
            self._spend(time, craft, 0.0)
            if slot.impaired is None:
                # (nor needs a replacement, if it did for its propellant)
                slot.worn, slot.pending = None, False
            self._expect(time, plane, position)
            return
        needed = slot.needed(time)
        shift = self._vacate(time, plane, position)
        self.history.restorations.append(
            Restoration(plane, position, needed, time, "service")
        )
        self._up(time, plane, position, serviced=craft)
        self._place(time, plane, position, shift)

    def _resume(self, time: float, craft: _Craft) -> _Craft:
        """A satellite that was refueled operates again, with all of its propellant (or
        one that was not, with the rest of it), and the rest of its life and those of its
        instruments, which did not age since it stopped."""
        waited = time - craft.paused
        craft.fails += waited
        craft.instruments = tuple(
            (failed + waited if failed > craft.paused else failed, name)
            for failed, name in craft.instruments
        )
        if craft.blind < math.inf:
            craft.blind = craft.instruments[-1][0]
        if craft.unfilled:
            craft.unfilled = False
        else:
            craft.filled, craft.spent, craft.moves = time, 0.0, 0
        self._spend(time, craft, 0.0)
        return craft

    # --- spares ordered by reorder points (see `Stocks`)

    def push_stocks(
        self, time: float, action: str, *payload: Any, last: bool = False
    ) -> None:
        """Schedules an action of the stocks of spares (after others at its time)."""
        self._push(time, "stocks", action, *payload, rank=int(last))

    def _on_stocks(self, time: float, action: str, *payload: Any) -> None:
        """The stocks of spares act."""
        getattr(self.stocks, action)(time, *payload)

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
                not unknown or self._missing(time, plane, position)
            ):
                continue
            if slot.craft is not None:
                ages.append(time - slot.craft.launched)
            elif self.deployment.transfers is None and (
                (plane, position) not in self.origins
            ):
                # (lost in its launch, or else on the way to its place)
                ages.append(time - slot.down)
        return tuple(ages)

    def next_due(self, time: float) -> float | None:
        """When the last event before reviews at a time is due, if any is left but for
        the rounding of its time (see `Stocks.review`)."""
        # (those of rank 1, such as the reviews of other planes, do not count)
        due = [at for (at, rank, _), *_ in self.events if rank < 1]
        return max((at for at in due if at <= time + _TOLERANCE), default=None)

    def store_spares(
        self, time: float, plane: int, spares: Sequence[Any] = (None,)
    ) -> None:
        """Spares wait in a plane, or take the places that wait for them: new ones
        (`None`), or those given (serviced, not needed after all, or that aged on their
        way)."""
        count = len(spares)
        if self.storage is not None:
            count = sum(self.storage.store(time, plane, item) for item in spares)
        elif self.services is not None:
            for item in spares:
                self.services.keep(plane, item)
        self._park(time, plane, count)
        if self.stocks is not None:
            self.stocks.fill(time, plane)

    def use_spare(self, time: float, plane: int, position: int) -> None:
        """A spare of a plane starts to drift to the place of a failed satellite."""
        self._relieve(plane, position)
        self._park(time, plane, -1)
        drift = self.policy.drift_years
        if drift is None:
            drift = self.deployment.planner.spare(plane)
        craft = None if self.services is None else self.services.take(plane)
        if self.storage is not None:
            craft = self.storage.take(plane)
            if craft.fails < time + drift:
                self._push(craft.fails, "stray", plane, position, craft.cause)
                return
        self._push(time + drift, "activate", plane, position, "orbit", craft)

    def _on_stray(self, time: float, plane: int, position: int, cause: str) -> None:
        """A spare fails on its way to the place of a failed satellite."""
        if plane not in self.retired:
            self._lose(time, plane, position, "orbit", cause)

    # --- spares that age (see `Storage`)

    def push_storage(self, time: float, action: str, *payload: Any) -> None:
        """Schedules an action of the spares that age."""
        self._push(time, "storage", action, *payload)

    def _on_storage(self, time: float, action: str, *payload: Any) -> None:
        """The spares that age act."""
        getattr(self.storage, action)(time, *payload)

    def known_spares(self, plane: int) -> int:
        """The spares in orbit of a plane, with those not yet known to have failed."""
        unknown = 0 if self.storage is None else len(self.storage.unknown[plane])
        return self.spares[plane] + unknown

    def store_parked(self, time: float, parking: int, count: int) -> None:
        """Spares are launched to a parking orbit."""
        if self.storage is not None:
            for _ in range(count):
                self.storage.store(time, self._line(0, parking))

    def find_parked(self, time: float, parking: int) -> None:
        """The spares of a parking orbit that failed are known, as a plane needs them."""
        if self.storage is not None:
            self.storage.discover(time, self._line(0, parking), None)

    def unknown_parked(self, parking: int) -> int:
        """The spares of a parking orbit that failed without it being known yet."""
        if self.storage is None:
            return 0
        return len(self.storage.unknown[self._line(0, parking)])

    def lose_spare(self, time: float, place: int, waits: bool) -> None:
        """A spare of a plane (or parking orbit) fails as it waits, or on the way there."""
        planes = len(self.deployment.planes)
        if place < planes:
            self._park(time, place, -int(waits))
        else:
            self.stocks.keep(time, place - planes, -1)
        self.history.spare_failures.append((time, place if place < planes else None))
        self._alert(time)

    def miss_spare(
        self, time: float, plane: int, arrival: float, ordered: bool
    ) -> None:
        """A spare that was to arrive in a plane at a time is known to have failed on
        the way."""
        if ordered and self.stocks is not None:
            self.stocks.miss(plane, arrival)
        self.replace_spares(time, plane, 1)

    def replace_spares(
        self, time: float, plane: int, count: int, needed: bool = False
    ) -> None:
        """Spares of a plane (or parking orbit) are known to have failed, in place of
        which its policy may order others (which it does anyway once one is needed, if it
        orders at reorder points), unless the plane has (or awaits) as many as it is to
        have, such as with a satellite that was not needed."""
        planes = len(self.deployment.planes)
        if plane >= planes:
            self.stocks.order_parking(time, plane - planes)
        elif self.stocks is not None:
            if not needed:
                self.stocks.order(time, plane)
        elif self.policy.restore and self.policy.replenish:
            kind = self.deployment.planes[plane].kind
            ordered = sum(
                item[0] == "spare"
                for booking in self.open.get(plane, ())
                for item in booking.items
            )
            held = self.known_spares(plane) + len(self.storage.coming[plane]) + ordered
            for _ in range(min(count, self.policy.orbit_spares_of(kind) - held)):
                self._replenish(time, plane)

    def order_spares(
        self, time: float, plane: int, count: int, parking: int | None = None
    ) -> float | None:
        """Orders spares of a plane from the ground (or of a parking orbit for the
        planes of its type), which share a launch, returning when they are expected, or
        `None` if they are not produced (see `_order`)."""
        kind = self.deployment.planes[plane].kind
        ready = self._order(time, kind, "spare", plane, count, parking)
        if ready is None:
            return None
        _, arrival = self._next_use(plane, ready, count, parking)
        self._book(plane, kind, ready, ("spare",), count, parking)
        return arrival

    def order_joint(self, time: float, loads: dict[int, int]) -> bool:
        """Orders spares of several types for a parking orbit that they share, in a launch
        of their own once all are ready, by the index of the stock of each type there:
        returns whether they are produced (see `_order`)."""
        parking = self.deployment.parking
        items = [(parking[index].kind, count) for index, count in loads.items()]
        earliest = time + self.policy.procurement_years
        if not self.deployment.schedule.sustained:
            ready = max(
                self.manifest.next_production(earliest, *item)[1] for item in items
            )
            if self.manifest.next_slot(ready) >= self.end:
                return False
        ready = max(self.manifest.produce(earliest, *item, "spare") for item in items)
        first = next(iter(loads))
        self._add_booking(
            _Booking(
                self.manifest.slot(ready),
                parking[first].plane,
                parking[first].kind,
                [("spare",)] * sum(loads.values()),
                parking=parking[first].orbit,
                loads=loads,
            )
        )
        return True

    def stock_spares(self, time: float, plane: int, count: int) -> float:
        """Produces the first satellites on the ground for a plane from a time,
        returning when they are ready."""
        kind = self.deployment.planes[plane].kind
        return self.manifest.produce(time, kind, count, "spare")

    def build_spares(
        self, time: float, plane: int, count: int, wait: float
    ) -> float | None:
        """Produces satellites on the ground for a plane, returning when they are ready,
        or `None` if they could not be launched, after a wait, before the end of the
        mission (see `_order`)."""
        kind = self.deployment.planes[plane].kind
        return self._order(time, kind, "spare", plane, count, wait=wait)

    def launch_spares(self, ready: float, plane: int, count: int) -> float | None:
        """Launches satellites on the ground to a plane once they are ready, returning
        when they are expected, or `None` if it is not before the end of the mission."""
        _, arrival = self._next_use(plane, ready, count)
        if arrival >= self.end and not self.deployment.schedule.sustained:
            return None
        self._book(plane, self.deployment.planes[plane].kind, ready, ("spare",), count)
        return arrival

    def _line(self, plane: int, parking: int | None) -> int:
        """The index of the launches of restorations and spares of a plane, or to a
        parking orbit."""
        return plane if parking is None else len(self.deployment.planes) + parking

    def _on_settle(
        self,
        time: float,
        plane: int,
        position: int,
        generation: int | None,
        craft: _Craft,
        source: str | None,
        lost: bool,
    ) -> None:
        """
        A satellite launched (or moved, without a generation yet) to a position
        arrives there, or fails on the way. If the plane was reconfigured
        meanwhile, it goes on to the next position of the satellites moved from
        there, if any (see `_on_reconfigure`).
        """
        slot = self.slots[plane, position]
        if source not in (None, "replacement"):
            slot.coming -= 1
        if lost:
            self._lose(time, plane, position, source, craft.cause)
            if craft.planned is not None:
                self._expect_planned(time, craft.planned, None)
        elif plane in self.retired:
            self._go_on(time, (plane, position), craft, source)
        elif generation is not None:
            self._settle(time, plane, position, generation, craft, source)
        elif slot.up is None or source is not None:
            # (or else its planned replacement is there already)
            generation = self._next_generation(slot)
            self._settle(time, plane, position, generation, craft, source)

    def _on_placed(self, time: float, plane: int, position: int) -> None:
        """
        A satellite that operates on its way arrives in a plane reconfigured
        meanwhile (if it did not fail before), and goes on as those that do not
        operate (see `_on_settle`).
        """
        slot = self.slots[plane, position]
        if slot.up is not None:
            self._close(plane, position, time)
            self._go_on(time, (plane, position), slot.craft, None)

    def _go_on(
        self,
        time: float,
        origin: tuple[int, int],
        craft: _Craft,
        source: str | None,
    ) -> None:
        """
        A satellite in a plane reconfigured moves to the next position of those
        moved from there, unless it leads nowhere (its last plane retired without
        it) or its planned replacement is there already.
        """
        target = self._target(*origin)
        if target is not None and (source is not None or self.slots[target].up is None):
            self._move(time, origin, craft, source)

    def _settle(
        self,
        time: float,
        plane: int,
        position: int,
        generation: int,
        craft: _Craft,
        source: str | None,
    ) -> None:
        """A satellite takes its position (see `_send`)."""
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
                    self._close(*origin, time)
                origin = self.origins.get(origin)
            if self.services is not None:
                self.services.cancel(slot.craft)
        restores = source not in (None, "replacement")
        # (a position that has not failed awaits a satellite moved from another)
        if (not slot.is_open and source != "replacement") or (
            restores and slot.down is None and slot.worn is None
        ):
            # not needed: a spare in orbit
            if self.storage is None:
                self.store_spares(time, plane)
            else:
                # (which goes on with its life, and with the propellant that it has)
                craft.paused, craft.unfilled = time, True
                self.store_spares(time, plane, [craft])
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
        self._place(time, plane, position, shift)

    def _vacate(self, time: float, plane: int, position: int) -> float:
        """A satellite leaves its position to its replacement, if it still operates,
        which takes its place wherever along the plane it is (or is going): returns
        the shift from that of the position."""
        if self.slots[plane, position].up is None:
            self.respacing.get(plane, {}).pop(position, None)
            return 0.0
        shift = self._shift(plane, position)
        self._close(plane, position, time)
        return shift

    def _move(
        self,
        time: float,
        origin: tuple[int, int],
        craft: _Craft,
        source: str | None,
    ) -> None:
        """Moves a satellite of a source (see `_send`) to the position of those
        moved from its own, where it arrives after the transfer, whose time is
        given or computed, with its delta-v (if it does not fail before, as one
        without the propellant for it does)."""
        target = self.history.moved_to[origin]
        transfer = self.moving_years[origin]
        if transfer is None:
            transfer = self.deployment.planner.move(
                origin, target, time - self.deployment.begin
            )
            self._spend(time, craft, self.deployment.transfers.delta_v)
        arrival = time + transfer
        self.history.moves.append(Move(time, *origin, *target, arrival))
        if craft.planned is not None:
            self._expect_planned(time, craft.planned, arrival)
        if source not in (None, "replacement"):
            self.slots[target].coming += 1
        lost = craft.ends < arrival  # (fails in transfer)
        end = craft.ends if lost else arrival
        self._push(end, "settle", *target, None, craft, source, lost)

    def _close(self, plane: int, position: int, time: float) -> None:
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
        self._leave(time, slot)
        index = self.drifting.pop((plane, position), None)
        if index is not None:
            item = self.history.transfers[index]
            self.history.transfers[index] = item._replace(end=min(item.arrival, time))

    def _restore(
        self,
        time: float,
        plane: int,
        position: int,
        source: str,
        serviced: _Craft | StoredSpare | None = None,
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
        self._up(time, plane, position, delta_v, after, serviced)
        self._place(time, plane, position, shift)

    def _park(self, time: float, plane: int, change: int) -> None:
        if change == 0:
            return
        if self.spares[plane] > 0:
            since = self.spares_since[plane]
            if time > since:
                self.history.parked.append((since, time, self.spares[plane]))
        self.spares[plane] += change
        self.spares_since[plane] = time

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
                or (plane, position) in self.awaited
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
            self._push(start, "reconfigure", retiring, pairs, stage.transfer_years)
        planes = [plane for plane in stage.planes if plane not in self.retired]
        launches = self.manifest.deploy(planes, start, self.end, filled)
        for plane in filled if self.stocks is not None else ():
            self.stocks.watch(start, plane, start)
        self._plan(launches, start)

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
        them (see `_on_planned`). A satellite on its way to a plane first arrives
        there, operating until then if it does on the way, and then moves (see
        `_on_settle` and `_on_placed`). The position of a satellite that failed
        then awaits restoration (by the policy), or its planned replacement.
        """
        self.retired.update(retiring)
        if self.services is not None:
            self.services.retire(retiring)
        for origin, place in pairs:
            self.moving_years[origin] = transfer
            self.history.moved_to[origin] = place
            self.origins[place] = origin
            slot = self.slots[origin]
            slot.pending = False
            if slot.up is None:
                if slot.down is not None:  # (not on its way for the first time)
                    self._await(time, origin)
                continue
            arrival = time
            if origin in self.drifting:
                arrival = self.history.transfers[self.drifting[origin]].arrival
            if arrival > time:
                self._push(arrival, "placed", *origin)
            else:
                self._close(*origin, time)
                self._go_on(time, origin, slot.craft, None)
        moved = {source for source, _ in pairs}
        for plane in retiring:
            for position in range(self.deployment.planes[plane].satellites):
                if (plane, position) not in moved:
                    self.history.retired[plane, position] = time
                slot = self.slots[plane, position]
                slot.pending, slot.worn = False, None
                if slot.up is not None and (plane, position) not in moved:
                    self._close(plane, position, time)
                    self.history.moves.append(
                        Move(time, plane, position, None, None, time)
                    )
            if self.spares[plane] > 0:
                self._park(time, plane, -self.spares[plane])
            if self.storage is not None:
                self.storage.retire(plane)

    def _await(self, time: float, origin: tuple[int, int]) -> None:
        """The position to which the satellites of another are moved awaits the
        restoration of one that failed: that on its way, if any, or another."""
        place = self._target(*origin)
        if place is None:
            return
        target = self.slots[place]
        target.down = time
        coming = self._is_coming(origin)
        if self.policy.restore and not coming and not target.pending:
            self._request(time, *place)
        if self.spacing is not None:
            self._push(time + self.policy.detection_years, "respace", place[0])

    def _lose(
        self, time: float, plane: int, position: int, source: str | None, cause: str
    ) -> None:
        """
        A satellite of a source (see `_send`) on its way to a position (or through
        it, if its plane is retired, see `_target`) fails. One that would restore
        another is restored again, from the first failure, and a planned
        replacement leaves the satellite it would replace, as one whose launch
        fails.
        """
        target = self._target(plane, position)
        if target is None:
            return
        self._alert(time)
        if source == "replacement":
            return
        slot = self.slots[target]
        if not slot.is_open:
            return
        if source is None:
            if slot.up is None:
                self._fail(time, *target, cause)
        elif slot.down is not None or slot.worn is not None:
            # (or else not needed, see `_settle`)
            down, slot.pending = slot.down, False
            self._fail(time, *target, cause)
            slot.down = down

    def _order(
        self,
        time: float,
        kind: Any,
        purpose: str,
        plane: int | None = None,
        count: int = 1,
        parking: int | None = None,
        wait: float = 0.0,
    ) -> float | None:
        """
        Orders satellites when they are needed, returning when they are ready, or
        `None` if it is not produced: if its launch to a plane, after a wait (or, without
        one, its stocking on the ground) would not be before the end of a
        mission that is not sustained, as of planned replacements (see
        `_Manifest.replace`).
        """
        earliest = time + self.policy.procurement_years
        if not self.deployment.schedule.sustained:
            _, used = self.manifest.next_production(earliest, kind, count)
            if plane is not None:
                _, used = self._next_use(plane, used + wait, count, parking)
            if used >= self.end:
                return None
        return self.manifest.produce(earliest, kind, count, purpose)

    def _next_use(
        self, plane: int, ready: float, count: int = 1, parking: int | None = None
    ) -> tuple[float, float]:
        """Gets the time of the launch of a plane (or to a parking orbit) for items
        that are ready at a time (see `_next_launch`), and that at which they reach
        it."""
        booking, slot = self._next_launch(plane, ready, count, parking)
        time = slot if booking is None else self._expected(booking)
        if parking is not None:
            return time, time
        return time, time + self._restoring_years(plane, [0])[0]

    def _next_launch(
        self, plane: int, ready: float, count: int = 1, parking: int | None = None
    ) -> tuple[_Booking | None, float]:
        """
        Gets the launch of a plane (or to a parking orbit) for items that are ready
        at a time: an open one that has room and flies once they are ready, but no
        later than a new one would, or else `None`, and the time of a new one
        (at the next launch slot after waiting the batch years).
        """
        latest = self.manifest.next_slot(ready + self.policy.batch_years)
        capacity = self.manifest.capacity(plane)
        for booking in self.open.get(self._line(plane, parking), []):
            time = self._expected(booking)
            if ready <= time <= latest and len(booking.items) + count <= capacity:
                return booking, latest
        return None, latest

    def _expected(self, booking: _Booking) -> float:
        """The time at which a launch of restorations or spares is to fly: in its
        turn, if it waits."""
        if booking.turn is None:
            return booking.time
        interval = self.deployment.schedule.launch_interval
        return self.release + (booking.turn - self.waited) * interval

    def _book(
        self,
        plane: int,
        kind: Any,
        ready: float,
        item: tuple,
        count: int = 1,
        parking: int | None = None,
    ) -> None:
        """
        Books an item (or several alike) that is ready at a time on a launch of a
        plane, or to a parking orbit (see `_next_launch`).
        """
        booking, _ = self._next_launch(plane, ready, count, parking)
        if booking is not None:
            booking.items.extend([item] * count)
            return
        time = self.manifest.slot(ready + self.policy.batch_years)
        self._add_booking(_Booking(time, plane, kind, [item] * count, parking=parking))

    def _add_booking(self, booking: _Booking) -> None:
        """Adds a launch of a plane, or to a parking orbit."""
        line = self._line(booking.plane, booking.parking)
        booking.booked = booking.time
        booking.order = self.launches_of_plane.get(line, 0)
        self.launches_of_plane[line] = booking.order + 1
        self.open.setdefault(line, []).append(booking)
        self._push(booking.time, "booking", booking)
