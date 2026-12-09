"""RunQC: run-level aggregation, robust outlier detection and run status.

Outliers use the modified z-score of Iglewicz and Hoaglin (1993):

    z = 0.6745 * (x - median) / MAD,   MAD = median(|x - median|)

Median and MAD are robust: one bad sample barely moves them, so it stands
out instead of dragging the reference towards itself (as it would with the
mean and SD). |z| > 3.5 is the usual cut-off.

With very similar samples MAD can be tiny, and then differences with no
practical meaning (99.97% vs 99.98% mapped) give huge z-scores. A floor on
MAD, as a fraction of the median, stops that: by default a value must differ
from the median by more than about 1% of it before it can be flagged.
"""

from __future__ import annotations

import csv
import statistics
from dataclasses import dataclass
from pathlib import Path

from germlineqc.mendelian import MendelianResult
from germlineqc.metrics import Metric
from germlineqc.status import QCStatus
from germlineqc.thresholds import Threshold

Z_CONST = 0.6745  # makes MAD comparable to an SD for normal data


@dataclass(frozen=True)
class RobustStats:
    n: int
    median: float
    mad: float
    minimum: float
    maximum: float

    @classmethod
    def of(cls, values: list[float]) -> "RobustStats":
        med = statistics.median(values)
        mad = statistics.median(abs(v - med) for v in values)
        return cls(len(values), med, mad, min(values), max(values))


def robust_z(value: float, stats: RobustStats, mad_floor: float = 0.01) -> float:
    """Modified z-score, with MAD floored at mad_floor * |median|.

    Returns 0.0 when there is no spread at all (every sample identical).
    """
    mad = max(stats.mad, mad_floor * abs(stats.median))
    if mad == 0:
        return 0.0
    return Z_CONST * (value - stats.median) / mad


def _number(text: str) -> float | None:
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


class RunQC:
    """All samples of one run, built from the per-sample QC records."""

    def __init__(self, records: list[dict[str, str]], z_cutoff: float = 3.5, mad_floor: float = 0.01):
        if not records:
            raise ValueError("no sample QC records given")
        self.records = records
        self.z_cutoff = z_cutoff
        self.mad_floor = mad_floor
        self.samples = list(dict.fromkeys(r["sample"] for r in records))

    @classmethod
    def from_long_tsv(cls, path: str | Path, **kwargs) -> "RunQC":
        with open(path, newline="") as fh:
            return cls(list(csv.DictReader(fh, delimiter="\t")), **kwargs)

    # ---- per-sample status ---------------------------------------------------
    def sample_status(self) -> dict[str, QCStatus]:
        """Each sample's overall status: the worst of its metrics."""
        out: dict[str, list[QCStatus]] = {s: [] for s in self.samples}
        for r in self.records:
            out[r["sample"]].append(QCStatus(r["status"]))
        return {s: QCStatus.worst(v) for s, v in out.items()}

    def pct_samples_passing(self) -> float:
        """% of samples not failing (PASS or WARN: WARN means review, not reject)."""
        st = self.sample_status().values()
        return 100 * sum(s is not QCStatus.FAIL for s in st) / len(self.samples)

    # ---- metric summaries and outliers ---------------------------------------
    def values(self) -> dict[str, dict[str, float]]:
        """{metric: {sample: value}} for numeric metrics only."""
        out: dict[str, dict[str, float]] = {}
        for r in self.records:
            v = _number(r["value"])
            if v is not None:
                out.setdefault(r["metric"], {})[r["sample"]] = v
        return out

    def stats(self) -> dict[str, RobustStats]:
        return {m: RobustStats.of(list(v.values())) for m, v in self.values().items()}

    def outlier_table(self) -> list[dict[str, str]]:
        """One row per sample x metric: value, run median, MAD, z, flag."""
        rows = []
        stats = self.stats()
        for metric, by_sample in self.values().items():
            st = stats[metric]
            for sample, value in by_sample.items():
                z = robust_z(value, st, self.mad_floor) if st.n >= 3 else 0.0
                rows.append({
                    "sample": sample,
                    "metric": metric,
                    "value": f"{value:.6g}",
                    "run_median": f"{st.median:.6g}",
                    "run_mad": f"{st.mad:.6g}",
                    "robust_z": f"{z:.3f}",
                    "outlier": "yes" if abs(z) > self.z_cutoff else "no",
                })
        return rows

    def outliers(self) -> list[dict[str, str]]:
        return [r for r in self.outlier_table() if r["outlier"] == "yes"]

    # ---- run status ----------------------------------------------------------
    def checks(
        self,
        thresholds: dict[str, Threshold],
        mendelian: list[MendelianResult] | None = None,
    ) -> list[Metric]:
        """Run-level metrics, each evaluated against its run threshold."""
        outliers = self.outliers()
        checks = [
            Metric("n_samples", float(len(self.samples)), "samples", "run", "germlineqc"),
            Metric("pct_samples_passing", self.pct_samples_passing(), "%", "run", "germlineqc"),
            Metric("n_outliers", float(len(outliers)), "sample x metric", "run", "germlineqc"),
        ]
        for r in mendelian or []:
            m = Metric("mendelian_error_rate", r.error_rate, "%", "trio", "bcftools +mendelian2")
            m.source = f"bcftools +mendelian2 ({r.trio}; {r.n_errors}/{r.n_informative} sites)"
            checks.append(m)

        known = {c.name for c in checks} | {"mendelian_error_rate"}
        unknown = set(thresholds) - known
        if unknown:
            raise ValueError(f"run thresholds given for unknown checks: {sorted(unknown)}")
        for c in checks:
            c.evaluate(thresholds.get(c.name))
        return checks

    @staticmethod
    def status(checks: list[Metric]) -> QCStatus:
        return QCStatus.worst(c.status for c in checks)
