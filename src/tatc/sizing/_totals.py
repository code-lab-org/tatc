"""
The base of budgets that write the total of their parts and read it back.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any

from pydantic import BaseModel, ConfigDict, computed_field, model_validator
from pydantic.functional_validators import ModelWrapValidatorHandler
from typing_extensions import Self


class TotaledBudget(BaseModel):
    """
    A budget whose `total` is computed from its parts. It is written with them
    (as by `model_dump`), so that a budget that is read back may have it, too,
    if it is that of its parts.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    @computed_field  # type: ignore[prop-decorator]
    @property
    def total(self) -> float:
        """float: The total of the parts."""
        raise NotImplementedError("total must be implemented in subclasses.")

    @model_validator(mode="wrap")
    @classmethod
    def _check_total(cls, data: Any, handler: ModelWrapValidatorHandler[Self]) -> Self:
        """
        Validates that a total given with the parts is theirs (but for
        rounding), rather than leave out one that differs.
        """
        if not isinstance(data, Mapping) or "total" not in data:
            return handler(data)
        budget = handler({key: value for key, value in data.items() if key != "total"})
        given = data["total"]
        if not isinstance(given, (int, float)) or not math.isclose(
            given, budget.total, rel_tol=1e-9, abs_tol=1e-9
        ):
            raise ValueError(
                f"the total is computed from the parts, as {budget.total}, not {given}"
            )
        return budget
