"""
Objects that keep results in memory (such as caches of the metrics of the
phases of missions, the targets of replicates, and the caches of their
observations), whose copies sent to the parallel workers of a study start
with empty memories.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import pickle
import threading
from collections.abc import Callable
from typing import Any

_SENDING = threading.local()
"""Whether a thread is pickling a value for the workers of a study."""


class Sent:
    """
    A value (a study) as it is sent to the parallel workers of a study, which is
    pickled once for them all (with functions defined in notebooks, if joblib is
    installed), or is the value itself for workers that are threads. Objects that
    it holds may then send what workers need of this session (see `is_sending`).

    Args:
        value (Any): The value.
    """

    # pylint: disable=too-few-public-methods

    def __init__(self, value: Any):
        self.value = value
        self._data: bytes | None = None
        self._lock = threading.Lock()

    def __reduce__(self) -> tuple:
        dumps = _get_dumps()
        with self._lock:
            if self._data is None:
                _SENDING.on = True
                try:
                    self._data = dumps(self.value)
                finally:
                    _SENDING.on = False
        return _receive, (self._data,)


def _get_dumps() -> Callable[[Any], bytes]:
    """Gets the function that pickles values: that of joblib's cloudpickle (or of
    cloudpickle itself, from which some distributions separate joblib), which
    pickles functions defined in notebooks, or else of `pickle`."""
    # pylint: disable=import-outside-toplevel
    try:
        from joblib.externals.cloudpickle import dumps
    except ImportError:
        try:
            from cloudpickle import dumps
        except ImportError:
            from pickle import dumps
    return dumps


def _receive(data: bytes) -> Sent:
    """Gets a value sent to a worker."""
    return Sent(pickle.loads(data))


def is_sending() -> bool:
    """Whether an object is being pickled for the workers of a study, which run
    with it as it is now, rather than for any other copy, which may be used once
    it (or the code of its functions) has changed."""
    return getattr(_SENDING, "on", False)


class Forgetful:
    """
    A mixin of objects that keep results in memory, in the attributes named
    by `_forgotten` (each a container, such as a dictionary), which their
    copies (such as those pickled for the parallel workers of a study) start
    without: empty containers of the same types.
    """

    # pylint: disable=too-few-public-methods

    _forgotten: tuple[str, ...] = ()

    def __getstate__(self) -> dict:
        state = self.__dict__.copy()
        for name in self._forgotten:
            state[name] = type(state[name])()
        return state
