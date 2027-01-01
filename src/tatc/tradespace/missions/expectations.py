"""
Exact expectations of the capability of missions without restoration over
their failures (`exact_expectations`), rather than from samples of their
histories (see `Deployment.simulate_many`), as the failures of a study
take them where they apply (see `Failures`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import itertools
import math
from typing import TYPE_CHECKING, NamedTuple

import numpy as np

from .failures import FailureModel
from .mission import _PHASE_COLUMNS, Capability, _position_names

if TYPE_CHECKING:
    from .deployment import Deployment

MAX_SETS = 4_096
"""The most sets of satellites that exact expectations enumerate by default
(see `exact_expectations`), as those of the failures of a study do (see
`Failures`): those of about 12 satellites, whose metrics they evaluate
(nearly every set) in about 35 times as many evaluations as 20 histories. Both
evaluate them again in each window of a mission, if several, so that the limit is
of each window, on average."""


class ExactExpectationsError(ValueError):
    """
    Raised if exact expectations do not apply to a mission (see
    `exact_expectations`): of a staged deployment, of a deployment whose
    policy restores failures, or of more sets of satellites than they
    enumerate. Its histories are simulated instead.
    """


class _Group(NamedTuple):
    """
    A launch group of a deployment without restoration (see
    `_launch_groups`): the positions of a launch of the deployment, which its
    planned replacements carry again, and probabilities at each time.
    """

    members: list[int]
    """The positions (in order of the planes' positions)."""
    operating: np.ndarray
    """The probability that exactly a given set of the satellites of the
    group operates, by their number (rows, from none to all) and time: as the
    satellites are of one type and launched together, it depends only on
    their number `a` of the `n` of the group, as the sum over its launches of
    the probability that the launch is the latest that succeeded times `S **
    a * (1 - S) ** (n - a)`, for the survival `S` of its satellites, and the
    probability that none has succeeded if `a` is 0."""
    expected: np.ndarray
    """The expected share of its satellites that operate."""
    launched: np.ndarray
    """Whether it has launched."""


def _launch_groups(
    deployment: Deployment, model: FailureModel, times: np.ndarray
) -> tuple[int, list[_Group]]:
    """
    Gets the number of positions of a deployment without restoration, and
    its launch groups (see `_Group`) at times.
    """
    offsets = np.cumsum([0] + [plane.satellites for plane in deployment.planes])
    launches: dict[tuple[int, int], list] = {}
    for launch in sorted(deployment.launches, key=lambda l: l.time):
        launches.setdefault((launch.plane, launch.first), []).append(launch)
    p = model.launch
    groups = []
    for (plane, first), sequence in launches.items():
        built = deployment.planes[plane].satellites
        members = [
            int(offsets[plane]) + position
            for position in range(first, min(first + sequence[0].satellites, built))
        ]
        if not members:
            continue
        life = model.life_of(sequence[0].kind)
        flown = np.array([[t >= launch.time for t in times] for launch in sequence])
        # launches after each one, up to each time
        later = np.flip(np.cumsum(np.flip(flown, axis=0), axis=0), axis=0) - flown
        weights = np.where(flown, (1 - p) * p**later, 0.0)
        survival = np.array(
            [
                (
                    np.ones(len(times))
                    if life is None
                    else life.survival(np.maximum(times - launch.time, 0.0))
                )
                for launch in sequence
            ]
        )
        # the probability that each launch so far is the latest that
        # succeeded is `weights`, and that none has is `p ** flown`
        size = len(members)
        operating = np.array(
            [
                np.sum(weights * survival**a * (1 - survival) ** (size - a), axis=0)
                for a in range(size + 1)
            ]
        )
        operating[0] += p ** flown.sum(axis=0)
        expected = np.sum(weights * survival, axis=0)
        groups.append(_Group(members, operating, expected, flown.any(axis=0)))
    return int(offsets[-1]), groups


def _get_sets(
    groups: list[_Group], count: int, levels: int
) -> list[tuple[float, tuple[int, ...]]]:
    """
    Gets the sets of positions of which at most `levels` are missing, each
    with the share of the mission's time in which exactly those positions
    operate, in expectation: the mean over the times of the product over the
    launch groups of the probability that exactly the active satellites of
    the group operate (see `_Group.operating`), which is the same for the
    sets that miss as many satellites of each group. Sets that never operate
    are left out.
    """
    group_of = {k: index for index, group in enumerate(groups) for k in group.members}
    shares: dict[tuple[int, ...], float] = {}
    sets = []
    for missing in range(levels + 1):
        for gone in itertools.combinations(range(count), missing):
            lost = [0] * len(groups)
            for position in gone:
                lost[group_of[position]] += 1
            key = tuple(lost)
            if key not in shares:
                probability = 1.0
                for group, number in zip(groups, key):
                    probability = probability * group.operating[-1 - number]
                shares[key] = float(np.mean(probability))
            if shares[key] > 0:
                active = tuple(k for k in range(count) if k not in gone)
                sets.append((shares[key], active))
    return sets


def _missing_levels(groups: list[_Group], count: int, tolerance: float) -> int:
    """
    Gets the most positions missing of the sets that exact expectations
    enumerate (see `exact_expectations`): the least number such that the
    sets of that many missing positions or fewer operate all but `tolerance`
    of the mission's time, in expectation. The distribution of the number
    missing at each time is the convolution over the launch groups of the
    distributions of theirs (each the probability of a set times the number
    of sets of its size), cheap to compute without enumerating the sets.
    """
    if not groups:
        return count
    distribution = np.zeros((count + 1, len(groups[0].launched)))
    distribution[0] = 1.0
    for group in groups:
        size = len(group.members)
        combined = np.zeros_like(distribution)
        for gone in range(size + 1):
            share = math.comb(size, gone) * group.operating[size - gone]
            combined[gone:] += share * distribution[: count + 1 - gone]
        distribution = combined
    covered = np.cumsum(distribution.mean(axis=1))
    reached = np.flatnonzero(covered >= 1 - tolerance - 1e-12)
    return int(reached[0]) if len(reached) > 0 else count


def _sets(count: int, levels: int) -> int:
    """The sets of `count` positions of which at most `levels` are missing."""
    return sum(math.comb(count, missing) for missing in range(levels + 1))


def _times(deployment: Deployment, steps: int) -> np.ndarray:
    """The times at which exact expectations integrate probabilities."""
    begin, end = deployment.begin, deployment.end
    return begin + (np.arange(steps) + 0.5) * (end - begin) / steps


def exact_expectations(
    deployment: Deployment,
    model: FailureModel,
    capability: Capability,
    *,
    tolerance: float = 1e-3,
    steps: int = 400,
    max_sets: int = MAX_SETS,
) -> dict[str, float]:
    """
    Computes the expected capability of a mission without restoration (of a
    deployment whose policy does not restore failed satellites, see
    `RestorationPolicy`, though they may be replaced as planned at the end
    of their design life) over its failures: the expectation of the mean of
    each metric over the phases of the mission (`<metric> mission`, as
    `summarize_phases` gives for one history) and of its availability
    (`availability`), exactly rather than from samples of histories (see
    `Deployment.simulate_many`).

    Without restoration, the satellites fail independently (but for the
    satellites of a launch, which a failed launch loses together), so that
    the probability that a set of satellites operates at a time is a product
    over the launches of their survival (see `Lifetime.survival`). The
    expected mean of a metric is the sum over the sets of satellites of the
    metric of each set (evaluated once, as with a `PhaseCache`) times the
    share of the mission's time in which exactly that set operates, in
    expectation (integrated over `steps` times). The sets are enumerated by
    the number of satellites missing until their shares cover all but
    `tolerance` of the mission's time (a number known before they are
    enumerated, from the distribution of the number missing), and evaluated
    in order of their shares until they do (`coverage`, the share covered,
    and `sets`, the sets evaluated); the expectation is over the sets
    evaluated.

    Without sampling error, an expectation estimates the mean of many
    histories with none of their variance (see `Deployment.simulate_many`),
    for missions of a few to about a dozen satellites, but evaluates the
    metrics of nearly every set (about `2 ** n` of `n` satellites, against
    the few sets that histories evaluate); for larger ones (whose sets
    number more than `max_sets`, which is known before any is enumerated),
    or with restoration (whose shared production and launches make failures
    dependent), simulate histories.

    The sets of a capability with several windows (see `MissionWindows`) are
    enumerated and evaluated over each, for the share of its interval in which
    they operate. `sets` counts those of every window, and `max_sets` limits
    their mean number by window, as histories are also evaluated over each.

    Args:
        deployment (Deployment): The deployment, whose policy does not
            restore failures.
        model (FailureModel): The failures.
        capability (Capability): The capability of the satellites (in the
            order of the planes, see `MissionHistory.phases`): their
            observations and metric (see `Capability.evaluate`).
        tolerance (float): The share of the mission's time that the sets
            evaluated may leave out.
        steps (int): The times at which the probabilities are integrated.
        max_sets (int): The most sets to enumerate (in each window, on
            average).

    Returns:
        dict[str, float]: the expected metrics

    Raises:
        ExactExpectationsError: if the deployment is staged (see `Stage`),
            whose launches depend on its rules, its policy restores failures,
            its launches may fly late or stand down (see `FailureModel`), its
            launches that may fail are shared by planes (and fail
            together, see `DeploymentSchedule.planes_per_launch`), its
            satellites transfer to their places (see `MissionTransfers`), are serviced
            in orbit (see `RestorationPolicy.servicing`), lose their
            instruments (see `FailureModel.instruments`), or run out of propellant (see
            `PropellantSupply`), or it has
            more sets to enumerate than `max_sets` (raised before
            any is enumerated).
    """
    if deployment.stages:
        raise ExactExpectationsError(
            "exact expectations need a deployment that is not staged: "
            + "simulate histories of a staged deployment instead"
        )
    if deployment.policy.restore:
        raise ExactExpectationsError(
            "exact expectations need a deployment whose policy does not restore "
            + "failures (RestorationPolicy(restore=False)): simulate histories instead"
        )
    if deployment.policy.respacings > 0:
        raise ExactExpectationsError(
            "exact expectations need satellites that keep their places, not that "
            + "move after others fail: simulate histories instead"
        )
    if deployment.policy.servicing is not None:
        raise ExactExpectationsError(
            "exact expectations need satellites that are not serviced in orbit: "
            + "simulate histories instead"
        )
    if model.loses_instruments:
        raise ExactExpectationsError(
            "exact expectations need satellites that keep their instruments until they "
            + "fail: simulate histories instead"
        )
    if deployment.propellant is not None:
        raise ExactExpectationsError(
            "exact expectations need satellites whose propellant does not limit their "
            + "lives: simulate histories instead"
        )
    if model.holds_launches:
        raise ExactExpectationsError(
            "exact expectations need launches that fly when they are planned, not "
            + "late or after a stand-down: simulate histories instead"
        )
    if model.launch > 0 and any(
        launch.vehicle is not None for launch in deployment.launches
    ):
        raise ExactExpectationsError(
            "exact expectations need launches that fail independently, not "
            + "launches shared by planes: simulate histories instead"
        )
    if any(launch.transfers for launch in deployment.launches):
        raise ExactExpectationsError(
            "exact expectations need satellites that operate from their launch, "
            + "not after transfers: simulate histories instead"
        )
    names = list(_position_names(deployment.planes, capability.names).values())
    # the times in the equal interval of each window of the mission
    windows = 1 if capability.windows is None else capability.windows.count
    times = _times(deployment, math.ceil(steps / windows) * windows)
    parts = []
    for part in np.split(times, windows):
        count, groups = _launch_groups(deployment, model, part)
        parts.append((part, groups, _missing_levels(groups, count, tolerance)))
    if sum(_sets(count, levels) for _, _, levels in parts) > max_sets * windows:
        raise ExactExpectationsError(
            "too many sets of satellites to enumerate: simulate histories"
        )
    # availability: the expected years of operation of the positions, as a
    # share of those of the planned deployment
    operating, planned = (
        sum(
            len(group.members) * float(np.mean(getattr(group, name)))
            for _, groups, _ in parts
            for group in groups
        )
        for name in ("expected", "launched")
    )
    availability = operating / planned if planned > 0 else math.nan
    totals: dict[str, float] = {}
    covered, sets = 0.0, 0
    for part, groups, levels in parts:
        middle = float(np.mean(part)) - deployment.begin
        enumerated = sorted(_get_sets(groups, count, levels), key=lambda item: -item[0])
        shares = np.cumsum([weight for weight, _ in enumerated])
        # the sets that cover all but the tolerance of the interval's time
        last = int(np.searchsorted(shares, 1 - tolerance)) + 1
        evaluated = float(shares[min(last, len(shares)) - 1])
        for weight, members in enumerated[:last]:
            # the metrics of the set, as of a phase in which it operates
            for name, value in capability((names[k] for k in members), middle).items():
                if name in _PHASE_COLUMNS:
                    continue
                name = f"{name} mission"
                share = weight / evaluated / windows
                totals[name] = totals.get(name, 0.0) + share * float(value)
            sets += 1
        covered += evaluated / windows
    totals.update(availability=availability, coverage=covered, sets=float(sets))
    return totals
