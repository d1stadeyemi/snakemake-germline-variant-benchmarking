"""Sex check from target coverage on chrX and chrY.

Depth on each sex chromosome's targets is compared with autosomal depth:
  female  chrX/autosome ~ 1.0, chrY/autosome ~ 0
  male    chrX/autosome ~ 0.5, chrY/autosome ~ 0.5 (less in practice: many
          chrY targets are hard to map, so a low cutoff is used)
The result is compared with the sex in the sample sheet. A mismatch is a
FAIL: it usually means a sample swap or a labelling error.
"""

from __future__ import annotations

import gzip
from pathlib import Path

from germlineqc.metrics import Metric
from germlineqc.status import QCStatus

AUTOSOMES = {f"chr{i}" for i in range(1, 23)} | {str(i) for i in range(1, 23)}


class SexCheck:
    """Infer sex from a mosdepth --by regions file and compare with expected."""

    def __init__(
        self,
        regions_bed: str | Path,
        expected: str,
        y_male_min: float = 0.1,
        y_female_max: float = 0.05,
        x_female_min: float = 0.75,
    ):
        self.path = Path(regions_bed)
        self.expected = expected.lower()
        self.y_male_min = y_male_min
        self.y_female_max = y_female_max
        self.x_female_min = x_female_min

    def depth_ratios(self) -> tuple[float | None, float | None]:
        """Length-weighted mean depth on chrX and chrY, relative to autosomes."""
        sums = {"auto": [0.0, 0], "X": [0.0, 0], "Y": [0.0, 0]}
        with gzip.open(self.path, "rt") as fh:
            for line in fh:
                chrom, start, end, *rest = line.rstrip("\n").split("\t")
                depth = float(rest[-1])  # last column is the mean depth
                length = int(end) - int(start)
                key = (
                    "auto" if chrom in AUTOSOMES
                    else "X" if chrom in ("chrX", "X")
                    else "Y" if chrom in ("chrY", "Y")
                    else None
                )
                if key:
                    sums[key][0] += depth * length
                    sums[key][1] += length
        auto = sums["auto"][0] / sums["auto"][1] if sums["auto"][1] else None

        def ratio(k: str) -> float | None:
            if not auto or not sums[k][1]:
                return None
            return (sums[k][0] / sums[k][1]) / auto

        return ratio("X"), ratio("Y")

    def infer(self) -> str:
        x, y = self.depth_ratios()
        if x is None or y is None:
            return "NA"  # e.g. a chr20-only test run has no sex chromosomes
        if y >= self.y_male_min:
            return "male"
        if y <= self.y_female_max and x >= self.x_female_min:
            return "female"
        return "ambiguous"

    def metrics(self) -> list[Metric]:
        x, y = self.depth_ratios()
        inferred = self.infer()
        if inferred == "NA":
            status = QCStatus.NA
        elif inferred == "ambiguous":
            status = QCStatus.WARN
        else:
            status = QCStatus.PASS if inferred == self.expected else QCStatus.FAIL
        return [
            Metric("chrX_autosome_depth_ratio", x, "", "identity", "mosdepth"),
            Metric("chrY_autosome_depth_ratio", y, "", "identity", "mosdepth"),
            Metric(
                "sex_check",
                f"{inferred} (expected {self.expected})",
                "",
                "identity",
                "mosdepth",
                status=status,
            ),
        ]
