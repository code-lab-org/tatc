"""
How the values of a design configure the parts of a `RestorationPolicy` (see `configure` and
`policy_space`): the policies of its spares, and its servicing.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import fields, replace
from typing import Any

from ..references import configure
from ..values import ChoiceValues, Values
from .resupply import JointResupply, SparesPolicy
from .servicing import ServicingPolicy

_OF_TYPE = {
    "order": "orders",
    "reorder": "reorders",
    "parking_level": "parking_levels",
    "flight_years": "flight_years",
    "size": "sizes",
}
"""dict[str, str]: The names in a design of the values of a type of satellite, and the
fields of a `JointSparesPolicy` (or a `JointResupply`) with those of every type."""


def _check_names(given: Mapping[Any, Any], known: set[Any], where: str) -> None:
    """Checks that a group of values for a `JointResupply` has any that it knows, and none
    of a `SparesPolicy` that it does not (others are ignored, see `configure`)."""
    unknown = ({item.name for item in fields(SparesPolicy)} - known) & set(given)
    if known.isdisjoint(given):
        unknown = set(given)
    if unknown:
        raise ValueError(
            f"a JointResupply has no values named {sorted(unknown, key=str)} {where} "
            + f"(there are {sorted(known, key=str)})"
        )


def _unwrap(value: Any) -> Any:
    """Gets the value of a choice, or another as it is."""
    return value.value if isinstance(value, ChoiceValues) else value


def _configure_joint(base: JointResupply, value: Values) -> JointResupply:
    """
    Gets the policy of types of satellite that share launches of a design (see
    `configure_resupply`), from that of a base: by the fields of a `JointResupply` and of
    its policy, by values of one type that are for every type (such as `order`, see
    `_OF_TYPE`, unless `orders` are given), and by groups of these for each type.
    """
    given = {name: _unwrap(item) for name, item in value.items()}
    names = {item.name for kind in (base, base.policy) for item in fields(kind)}
    every = set(_OF_TYPE) - names
    policy = given.pop("policy", base.policy)
    if isinstance(policy, Values):
        policy = configure(base.policy, policy)
    policy = configure(policy, given)
    # (at once, as both may have another number of types)
    joint = configure(base, given, policy=policy)
    if value:
        _check_names(value, names | every | set(joint.kinds), "for every type")
    alike = {name: given[name] for name in every if name in given}
    alike = {n: item for n, item in alike.items() if _OF_TYPE[n] not in given}
    groups = [(index, alike) for index in range(len(joint.kinds))]
    for index, kind in enumerate(joint.kinds):
        if kind in given and kind not in names:
            group = given[kind]
            if not isinstance(group, Values):
                raise ValueError(
                    f"a JointResupply needs a group of values of type {kind!r}, not "
                    + f"{group!r}"
                )
            if group:
                _check_names(group, set(_OF_TYPE), f"for type {kind!r}")
            groups.append((index, group))
    sizes = list(joint.sizes)
    values = {
        name: list(getattr(policy, name))
        for name in _OF_TYPE.values()
        if name != "sizes"
    }
    for index, group in groups:
        for name, field_name in _OF_TYPE.items():
            if name in group:
                items = sizes if name == "size" else values[field_name]
                items[index] = _unwrap(group[name])
    return replace(joint, sizes=sizes, policy=replace(policy, **values))


def configure_resupply(base: Any, value: Any) -> Any:
    """
    Gets the policy of the spares by reorder points of a design (see `configure`),
    from that of a base policy (the default if it has none): a group of the values of
    a `SparesPolicy` (see `spares_space`), or of an `OrderPolicy` if the base policy has
    one, configures it (or that of each type of satellite), and a group of others gives
    that of each type of satellite. A group configures a `JointResupply` and its policy
    (see `_configure_joint`).
    """
    value = _unwrap(value)
    if not isinstance(value, Values):
        return value
    if isinstance(base, JointResupply):
        return _configure_joint(base, value)
    policies = tuple(base.values()) if isinstance(base, Mapping) else (base,)
    if all(policy is None for policy in policies):
        policies = (SparesPolicy,)
    names = {
        item.name
        for policy in policies
        if policy is not None
        for item in fields(policy)
    }
    if value and names.isdisjoint(value):
        bases = base if isinstance(base, Mapping) else dict.fromkeys(value, base)
        return {
            kind: configure_resupply(bases.get(kind), item)
            for kind, item in value.items()
        }
    if isinstance(base, Mapping):
        return {kind: configure(item, value) for kind, item in base.items()}
    return configure(SparesPolicy() if base is None else base, value)


def configure_servicing(base: Any, value: Any) -> Any:
    """
    Gets the servicing of a design (see `configure`), from that of a base policy (the
    default if it has none), which a group of the values of its fields configures.
    """
    value = _unwrap(value)
    if not isinstance(value, Values):
        return value
    return configure(ServicingPolicy() if base is None else base, value)
