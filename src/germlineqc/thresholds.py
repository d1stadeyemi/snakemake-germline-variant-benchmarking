"""PASS/WARN/FAIL rules for numeric metrics, loaded from YAML."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import yaml

from germlineqc.status import QCStatus

Direction = Literal["min", "max", "range"]
Limit = float | tuple[float, float]


@dataclass(frozen=True)
class Threshold:
    """One metric's rule.

    direction:
        min    value must be at least the limit (e.g. % bases >= 20x)
        max    value must be at most the limit (e.g. % duplicates)
        range  value must lie inside [low, high] (e.g. Ti/Tv)
    A value that breaks the fail limit is FAIL, one that breaks only the warn
    limit is WARN, anything else PASS. Values exactly on a limit pass it.
    """

    metric: str
    direction: Direction
    warn: Limit
    fail: Limit

    def __post_init__(self) -> None:
        if self.direction not in ("min", "max", "range"):
            raise ValueError(f"{self.metric}: unknown direction {self.direction!r}")
        if self.direction == "range":
            for name, lim in (("warn", self.warn), ("fail", self.fail)):
                if not (isinstance(lim, tuple) and len(lim) == 2 and lim[0] <= lim[1]):
                    raise ValueError(f"{self.metric}: {name} must be [low, high]")
            if not (self.fail[0] <= self.warn[0] and self.warn[1] <= self.fail[1]):
                raise ValueError(f"{self.metric}: warn range must lie inside fail range")
        elif self.direction == "min" and self.fail > self.warn:
            raise ValueError(f"{self.metric}: for 'min', fail must be <= warn")
        elif self.direction == "max" and self.fail < self.warn:
            raise ValueError(f"{self.metric}: for 'max', fail must be >= warn")

    def _breaks(self, value: float, limit: Limit) -> bool:
        if self.direction == "min":
            return value < limit
        if self.direction == "max":
            return value > limit
        low, high = limit
        return value < low or value > high

    def evaluate(self, value: float | None) -> QCStatus:
        """Status of a value under this rule; missing or NaN values give NA."""
        if value is None or (isinstance(value, float) and math.isnan(value)):
            return QCStatus.NA
        if self._breaks(value, self.fail):
            return QCStatus.FAIL
        if self._breaks(value, self.warn):
            return QCStatus.WARN
        return QCStatus.PASS

    def describe(self) -> tuple[str, str]:
        """Human-readable warn and fail limits, for reports."""

        def fmt(lim: Limit) -> str:
            if self.direction == "range":
                return f"{lim[0]:g}-{lim[1]:g}"
            sign = ">=" if self.direction == "min" else "<="
            return f"{sign}{lim:g}"

        return fmt(self.warn), fmt(self.fail)

    @classmethod
    def from_dict(cls, metric: str, spec: dict) -> "Threshold":
        def lim(x):
            return tuple(float(v) for v in x) if isinstance(x, list) else float(x)

        try:
            return cls(metric, spec["direction"], lim(spec["warn"]), lim(spec["fail"]))
        except KeyError as e:
            raise ValueError(f"{metric}: threshold is missing {e}") from None


def load_thresholds(path: str | Path, level: str = "sample") -> dict[str, Threshold]:
    """Read the `level` section (sample or run) of a thresholds YAML file."""
    data = yaml.safe_load(Path(path).read_text()) or {}
    section = data.get(level) or {}
    return {name: Threshold.from_dict(name, spec) for name, spec in section.items()}
