"""
Methods to cache computed values on objects.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import weakref
from collections.abc import Callable, Hashable
from typing import Any, TypeVar

T = TypeVar("T")

_CACHE = "_cache"
"""Name of the attribute in an object's `__dict__` that holds its cache."""


class _Cache(dict):
    """
    Values cached on an object, which are neither copied nor pickled with
    it: some (such as Skyfield satellites) cannot be pickled, as needed to
    send objects to other processes. A copy of an object (for example, from
    pydantic's `model_copy`) or an unpickled object starts with an empty
    cache. Caches are equal to each other, since their values are computed
    from the objects' fields, so that they do not change whether objects
    are equal (and a value cached on itself, as an element already
    maintained on its repeat ground track is, does not recurse).
    """

    __hash__ = None  # type: ignore[assignment]

    def __init__(self, owner: Any = None):
        """
        Initializes a cache.

        Args:
            owner (Any): The object that owns the cache, or `None`. It is held
                by a weak reference, not its `id`, which Python reuses for
                another object once the owner is deleted.
        """
        super().__init__()
        self._owner = None if owner is None else weakref.ref(owner)

    def is_owned_by(self, obj: Any) -> bool:
        """
        Checks whether an object owns the cache.

        Args:
            obj (Any): The object.

        Returns:
            bool: True, if it does
        """
        return self._owner is not None and self._owner() is obj

    def __eq__(self, other: object) -> bool:
        return isinstance(other, _Cache)

    def __ne__(self, other: object) -> bool:
        return not isinstance(other, _Cache)

    def __copy__(self) -> "_Cache":
        return _Cache()

    def __deepcopy__(self, memo: dict) -> "_Cache":
        return _Cache()

    def __reduce__(self) -> tuple:
        return (_Cache, ())


def get_cached(
    obj: Any,
    name: str,
    key: Hashable,
    compute: Callable[[], T],
) -> T:
    """
    Gets a value cached on an object, computing (and caching) it if it is not
    cached with the same key.

    The value is stored alongside the key, which identifies the inputs from
    which it is computed (such as the object's field values, but not the `id`
    of an object, which another may reuse), in a cache in
    the object's `__dict__` that is neither copied nor pickled with the
    object. A shallow copy of a pydantic model (from `model_copy`) shares its
    `__dict__` values, so a cache owned by another object is replaced.

    Args:
        obj (Any): The object on which the value is cached (which must support
            weak references, as pydantic models do).
        name (str): The name of the cached value.
        key (Hashable): The key of the inputs from which the value is computed.
        compute (Callable[[], T]): Computes the value.

    Returns:
        T: the value
    """
    cache = obj.__dict__.get(_CACHE)
    if not isinstance(cache, _Cache) or not cache.is_owned_by(obj):
        cache = _Cache(obj)
        obj.__dict__[_CACHE] = cache
    cached = cache.get(name)
    if cached is None or cached[0] != key:
        cached = (key, compute())
        cache[name] = cached
    return cached[1]
