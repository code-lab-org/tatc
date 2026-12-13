"""
Tradespace Analysis Toolkit for Constellations (TAT-C)
"""

# set before the packages are imported, which may read it
__version__ = "3.9.2"

# pylint: disable=wrong-import-position
from ._core.moved import install as _install_moved_modules

# the former paths of moved modules import them (deprecated)
_install_moved_modules()

from . import (
    analysis,
    catalog,
    config,
    constants,
    export,
    generation,
    resources,
    schemas,
    utils,
)

__all__ = [
    "analysis",
    "catalog",
    "config",
    "constants",
    "export",
    "generation",
    "resources",
    "schemas",
    "utils",
]
