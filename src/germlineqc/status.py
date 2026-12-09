"""QC status values and how they combine."""

from __future__ import annotations

from enum import Enum
from typing import Iterable


class QCStatus(Enum):
    """Outcome of a QC check.

    NA means "not evaluated": the metric is informational, has no threshold,
    or could not be computed (e.g. a sex check on a chr20-only test run).
    """

    PASS = "PASS"
    WARN = "WARN"
    FAIL = "FAIL"
    NA = "NA"

    @property
    def severity(self) -> int:
        return {"NA": -1, "PASS": 0, "WARN": 1, "FAIL": 2}[self.value]

    @classmethod
    def worst(cls, statuses: Iterable["QCStatus"]) -> "QCStatus":
        """Most severe status; NA is ignored. All NA (or none) gives NA."""
        evaluated = [s for s in statuses if s is not cls.NA]
        if not evaluated:
            return cls.NA
        return max(evaluated, key=lambda s: s.severity)

    def __str__(self) -> str:
        return self.value
