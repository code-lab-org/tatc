"""
Helpers shared by the unit tests of trade studies.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""


class Calls(list):
    """
    A list of the calls of a study's function, which describes itself alike
    whatever it holds, so that a store reuses results as it grows.
    """

    def __fingerprint__(self):
        return "calls"
