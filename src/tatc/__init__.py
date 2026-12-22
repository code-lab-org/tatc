"""
Tradespace Analysis Toolkit for Constellations (TAT-C)
"""

import sys as _sys
from typing import Any as _Any

# set before the packages are imported, which may read it
__version__ = "3.11.0"

# pylint: disable=wrong-import-position
from ._core.moved import install as _install_moved_modules

# the former paths of moved modules import them (deprecated)
_install_moved_modules()

# the resources of the package (data only, without code)
from . import resources

__all__ = [
    "analysis",
    "catalog",
    "config",
    "constants",
    "export",
    "generation",
    "preprocess",
    "resources",
    "schemas",
    "sizing",
    "tradespace",
    "utils",
    "visualization",
]


def __getattr__(name: str) -> _Any:
    # the packages, each imported when first used (so that importing TAT-C,
    # or one of its packages, does not import the others); each is imported
    # by a statement (which fingerprints of trade studies follow) of its full
    # name (as "from . import" would ask this function for it again)
    # pylint: disable=import-outside-toplevel,import-self,redefined-outer-name
    # pylint: disable=unused-import,too-many-branches
    if name == "analysis":
        import tatc.analysis
    elif name == "catalog":
        import tatc.catalog
    elif name == "config":
        import tatc.config
    elif name == "constants":
        import tatc.constants
    elif name == "export":
        import tatc.export
    elif name == "generation":
        import tatc.generation
    elif name == "preprocess":
        import tatc.preprocess
    elif name == "schemas":
        import tatc.schemas
    elif name == "sizing":
        import tatc.sizing
    elif name == "tradespace":
        import tatc.tradespace
    elif name == "utils":
        import tatc.utils
    elif name == "visualization":
        import tatc.visualization
    else:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    return _sys.modules[f"{__name__}.{name}"]


def __dir__() -> list[str]:
    return sorted({*globals(), *__all__})
