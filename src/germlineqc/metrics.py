"""The Metric value object."""

from __future__ import annotations

from dataclasses import dataclass, field

from germlineqc.status import QCStatus
from germlineqc.thresholds import Threshold


@dataclass
class Metric:
    """One QC measurement for one sample.

    A numeric metric gets its status from a Threshold. A categorical metric
    (such as the sex check) can carry its own status, set by whatever
    computed it. Metrics with neither are informational (status NA).
    """

    name: str
    value: float | str | None
    unit: str = ""
    category: str = ""
    source: str = ""
    status: QCStatus = QCStatus.NA
    threshold: Threshold | None = field(default=None, repr=False)

    def evaluate(self, threshold: Threshold | None) -> QCStatus:
        """Apply a threshold (numeric metrics only) and store the result."""
        if threshold is not None and not isinstance(self.value, str):
            self.threshold = threshold
            self.status = threshold.evaluate(self.value)
        return self.status

    def formatted_value(self) -> str:
        if self.value is None:
            return "NA"
        if isinstance(self.value, float):
            return f"{self.value:.4g}" if abs(self.value) < 1e5 else f"{self.value:.0f}"
        return str(self.value)

    def to_record(self, sample_id: str) -> dict[str, str]:
        warn, fail = self.threshold.describe() if self.threshold else ("", "")
        return {
            "sample": sample_id,
            "category": self.category,
            "metric": self.name,
            "value": self.formatted_value(),
            "unit": self.unit,
            "status": str(self.status),
            "warn_limit": warn,
            "fail_limit": fail,
            "source": self.source,
        }
