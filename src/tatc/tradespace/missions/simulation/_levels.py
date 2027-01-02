"""
The satellites that wait in each of several places as a mission is simulated.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Any


class Levels:
    """
    How many satellites wait in each of several places, and since when.

    Args:
        places (int): The number of places.
        spans (list): The spans of time of a history, to which those are added in which
            any wait: the start, the end, and the number of satellites.
        since (float | None): When the places are first there, or `None` if not yet.
    """

    def __init__(self, places: int, spans: list[Any], since: float | None):
        self.counts = [0] * places
        self.since: list[float | None] = [since] * places
        self.spans = spans

    def change(self, time: float, place: int, change: int) -> None:
        """Changes the satellites that wait in a place."""
        since, count = self.since[place], self.counts[place]
        if count > 0 and since is not None and time > since:
            self.spans.append((since, time, count))
        self.counts[place] += change
        self.since[place] = time

    def finish(self, time: float) -> None:
        """Ends the mission."""
        for place in range(len(self.counts)):
            self.change(time, place, 0)
