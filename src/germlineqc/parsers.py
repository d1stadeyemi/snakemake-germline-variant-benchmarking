"""Parsers: one class per tool output, all sharing the Parser interface.

Each parser turns one file (or a small set of files from one tool) into a
list of Metric objects. Percentages are reported on a 0-100 scale.
"""

from __future__ import annotations

import gzip
import json
from abc import ABC, abstractmethod
from pathlib import Path

from germlineqc.metrics import Metric


class Parser(ABC):
    """Common interface: parse(path) -> list[Metric]."""

    tool: str = ""
    category: str = ""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        if not self.path.exists():
            raise FileNotFoundError(f"{self.tool} output not found: {self.path}")

    @abstractmethod
    def parse(self) -> list[Metric]:
        """Read the file and return its metrics."""

    def metric(self, name: str, value, unit: str = "", category: str | None = None) -> Metric:
        """Build a Metric that records this parser's tool and category."""
        return Metric(name, value, unit, category or self.category, self.tool)


def _pct(numerator: float, denominator: float) -> float | None:
    return 100.0 * numerator / denominator if denominator else None


def _num(text: str | None, scale: float = 1.0) -> float | None:
    """Parse a number, or None for Picard's '?' and other undefined values."""
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return None if value != value else value * scale  # NaN -> None


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def read_picard_metrics(path: Path) -> dict[str, str]:
    """First row of the METRICS table in a Picard metrics file, as a dict."""
    lines = path.read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("## METRICS CLASS"):
            header = lines[i + 1].split("\t")
            values = lines[i + 2].split("\t")
            values += [""] * (len(header) - len(values))
            return dict(zip(header, values))
    raise ValueError(f"{path}: no '## METRICS CLASS' section found")


# ---- reads -------------------------------------------------------------------
class FastpParser(Parser):
    """fastp JSON report: read counts, base quality, trimming outcome."""

    tool, category = "fastp", "reads"

    def parse(self) -> list[Metric]:
        d = json.loads(self.path.read_text())
        before = d["summary"]["before_filtering"]
        after = d["summary"]["after_filtering"]
        adapter_reads = d.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0)
        return [
            self.metric("total_reads", float(before["total_reads"]), "reads"),
            self.metric("pct_q30", 100 * before["q30_rate"], "%"),
            self.metric("pct_reads_kept", _pct(after["total_reads"], before["total_reads"]), "%"),
            self.metric("pct_adapter_trimmed", _pct(adapter_reads, before["total_reads"]), "%"),
        ]


# ---- alignment ---------------------------------------------------------------
class SamtoolsStatsParser(Parser):
    """samtools stats: mapping, pairing, insert size, mismatch rate."""

    tool, category = "samtools stats", "alignment"

    def parse(self) -> list[Metric]:
        sn: dict[str, float] = {}
        insert_hist: list[tuple[int, int]] = []
        for line in self.path.read_text().splitlines():
            fields = line.split("\t")
            if fields[0] == "SN":
                sn[fields[1].rstrip(":")] = float(fields[2])
            elif fields[0] == "IS":
                insert_hist.append((int(fields[1]), int(fields[2])))
        total = sn["raw total sequences"]
        return [
            self.metric("pct_mapped", _pct(sn["reads mapped"], total), "%"),
            self.metric("pct_properly_paired", _pct(sn["reads properly paired"], total), "%"),
            self.metric("median_insert_size", self._median(insert_hist), "bp"),
            self.metric("pct_mismatch", 100 * sn["error rate"], "%"),
        ]

    @staticmethod
    def _median(hist: list[tuple[int, int]]) -> float | None:
        """Median insert size from samtools' IS histogram (size, pair count)."""
        total = sum(n for _, n in hist)
        if not total:
            return None
        cum = 0
        for size, n in hist:
            cum += n
            if cum >= total / 2:
                return float(size)
        return None


class PicardDupParser(Parser):
    """Picard MarkDuplicates metrics: duplicate rate."""

    tool, category = "Picard MarkDuplicates", "alignment"

    def parse(self) -> list[Metric]:
        m = read_picard_metrics(self.path)
        return [self.metric("pct_duplicates", _num(m["PERCENT_DUPLICATION"], 100), "%")]


# ---- coverage ----------------------------------------------------------------
class HsMetricsParser(Parser):
    """Picard CollectHsMetrics: capture efficiency and coverage evenness.

    pct_on_near_target is Picard's PCT_SELECTED_BASES: bases on or within
    250 bp of a target. FOLD_80_BASE_PENALTY is how much more sequencing
    would lift 80% of target bases to the mean coverage (1.0 = perfectly
    even).
    """

    tool, category = "Picard CollectHsMetrics", "coverage"

    def parse(self) -> list[Metric]:
        m = read_picard_metrics(self.path)
        return [
            self.metric("median_target_depth", _num(m["MEDIAN_TARGET_COVERAGE"]), "x"),
            self.metric("pct_on_near_target", _num(m["PCT_SELECTED_BASES"], 100), "%"),
            self.metric("fold80_penalty", _num(m["FOLD_80_BASE_PENALTY"]), ""),
            self.metric("pct_zero_cvg_targets", _num(m["ZERO_CVG_TARGETS_PCT"], 100), "%"),
        ]


class MosdepthParser(Parser):
    """mosdepth summary (mean depth over targets) plus its thresholds file."""

    tool, category = "mosdepth", "coverage"

    def __init__(self, path: str | Path, thresholds: str | Path):
        super().__init__(path)
        self.thresholds = Path(thresholds)
        if not self.thresholds.exists():
            raise FileNotFoundError(f"mosdepth thresholds not found: {self.thresholds}")

    def parse(self) -> list[Metric]:
        mean = None
        for line in self.path.read_text().splitlines():
            fields = line.split("\t")
            if fields[0] == "total_region":
                mean = float(fields[3])
        if mean is None:
            raise ValueError(f"{self.path}: no total_region line (was --by used?)")
        pct = self._pct_at_thresholds()
        return [
            self.metric("mean_target_depth", mean, "x"),
            self.metric("pct_target_20x", pct.get("20X"), "%"),
            self.metric("pct_target_30x", pct.get("30X"), "%"),
        ]

    def _pct_at_thresholds(self) -> dict[str, float | None]:
        """% of target bases at or above each depth threshold column."""
        total = 0
        covered: dict[str, int] = {}
        with _open_text(self.thresholds) as fh:
            header = fh.readline().lstrip("#").rstrip("\n").split("\t")
            cols = header[4:]
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                total += int(fields[2]) - int(fields[1])
                for col, val in zip(cols, fields[4:]):
                    covered[col] = covered.get(col, 0) + int(val)
        return {col: _pct(n, total) for col, n in covered.items()}


# ---- variants ----------------------------------------------------------------
class BcftoolsStatsParser(Parser):
    """bcftools stats (run with -s - for per-sample genotype counts)."""

    tool, category = "bcftools stats", "variants"

    def parse(self) -> list[Metric]:
        sn: dict[str, float] = {}
        ti_tv = het = hom_alt = None
        for line in self.path.read_text().splitlines():
            fields = line.split("\t")
            if fields[0] == "SN":
                sn[fields[2].rstrip(":")] = float(fields[3])
            elif fields[0] == "TSTV":
                ti_tv = float(fields[4])
            elif fields[0] == "PSC":
                # PSC id sample nRefHom nNonRefHom nHets ...
                hom_alt, het = float(fields[4]), float(fields[5])
        het_hom = het / hom_alt if het is not None and hom_alt else None
        return [
            self.metric("n_snvs", sn.get("number of SNPs"), "variants"),
            self.metric("n_indels", sn.get("number of indels"), "variants"),
            self.metric("ti_tv", ti_tv, ""),
            self.metric("het_hom_ratio", het_hom, ""),
        ]
