"""SampleQC: all metrics of one sample, evaluated against thresholds."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

from germlineqc.metrics import Metric
from germlineqc.parsers import (
    BcftoolsStatsParser,
    FastpParser,
    HsMetricsParser,
    MosdepthParser,
    Parser,
    PicardDupParser,
    SamtoolsStatsParser,
)
from germlineqc.sex import SexCheck
from germlineqc.status import QCStatus
from germlineqc.thresholds import Threshold

RECORD_FIELDS = [
    "sample", "category", "metric", "value", "unit",
    "status", "warn_limit", "fail_limit", "source",
]


@dataclass
class SampleQC:
    """One sample's QC: gather metrics, evaluate them, export them."""

    sample_id: str
    metrics: list[Metric] = field(default_factory=list)

    @classmethod
    def from_files(
        cls,
        sample_id: str,
        expected_sex: str,
        fastp: str,
        samtools_stats: str,
        dup_metrics: str,
        hs_metrics: str,
        mosdepth_summary: str,
        mosdepth_thresholds: str,
        mosdepth_regions: str,
        bcftools_stats: str,
    ) -> "SampleQC":
        parsers: list[Parser] = [
            FastpParser(fastp),
            SamtoolsStatsParser(samtools_stats),
            PicardDupParser(dup_metrics),
            MosdepthParser(mosdepth_summary, mosdepth_thresholds),
            HsMetricsParser(hs_metrics),
            BcftoolsStatsParser(bcftools_stats),
        ]
        metrics = [m for p in parsers for m in p.parse()]
        metrics += SexCheck(mosdepth_regions, expected_sex).metrics()
        return cls(sample_id, metrics)

    def evaluate(self, thresholds: dict[str, Threshold]) -> "SampleQC":
        """Apply each metric's threshold, if one is configured."""
        names = {m.name for m in self.metrics}
        unknown = set(thresholds) - names
        if unknown:
            raise ValueError(f"thresholds given for unknown metrics: {sorted(unknown)}")
        for m in self.metrics:
            m.evaluate(thresholds.get(m.name))
        return self

    @property
    def status(self) -> QCStatus:
        """Overall status: the worst of all evaluated metrics."""
        return QCStatus.worst(m.status for m in self.metrics)

    def counts(self) -> dict[QCStatus, int]:
        return {s: sum(m.status is s for m in self.metrics) for s in QCStatus}

    def failing(self) -> list[str]:
        return [m.name for m in self.metrics if m.status in (QCStatus.WARN, QCStatus.FAIL)]

    def records(self) -> list[dict[str, str]]:
        return [m.to_record(self.sample_id) for m in self.metrics]

    def write_tsv(self, path: str | Path) -> None:
        """Long format: one row per metric."""
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=RECORD_FIELDS, delimiter="\t")
            w.writeheader()
            w.writerows(self.records())
