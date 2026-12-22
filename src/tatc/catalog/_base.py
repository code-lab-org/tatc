"""
Helpers that the schemas of the catalog share.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Sequence
from typing import Any

from pydantic import BaseModel, ConfigDict


class CatalogModel(BaseModel):
    """
    Base class that rejects unknown fields, as catalog files are written by hand.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)


def get_digest(content: dict[str, Any]) -> str:
    """
    Gets the digest of the values of a configuration (of an instrument or a
    system) that affect analysis results, with which a validation record
    identifies the configuration it tested.
    """
    encoded = json.dumps(content, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def check_provenance(described: set[str], provenance: dict[str, Any]) -> None:
    """
    Checks that each value has a provenance.
    """
    if described != set(provenance):
        raise ValueError(
            "each value needs provenance: "
            f"{sorted(described.symmetric_difference(provenance))}"
        )


def as_list(values: str | Sequence[str]) -> list[str]:
    """Gets identifiers given as one string or a sequence of strings."""
    return [values] if isinstance(values, str) else list(values)
