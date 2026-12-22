"""
The catalog's loader, for the schemas that it loads, which import it only when
they need it.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Any


def get_loader() -> Any:
    """
    Gets the catalog's loader, which finds the entries, systems, and spacecraft
    that others name; deferred, as the loader imports the schemas.
    """
    # pylint: disable-next=import-outside-toplevel,cyclic-import
    from . import loader

    return loader
