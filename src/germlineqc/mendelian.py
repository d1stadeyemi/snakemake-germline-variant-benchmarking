"""Trio Mendelian consistency from `bcftools +mendelian2 -m c` output.

At each site where child, father and mother all have called genotypes, the
child's genotype must be explainable by one allele from each parent. A site
where it is not is a Mendelian error: at least one of the three genotypes is
wrong (or, rarely, a de novo mutation, about 1-2 per exome). The error rate is
a direct, truth-set-free measure of genotyping accuracy.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from germlineqc.metrics import Metric
from germlineqc.parsers import Parser


@dataclass(frozen=True)
class MendelianResult:
    trio: str            # "child,father,mother"
    n_consistent: int    # consistent sites with at least one ALT allele
    n_errors: int
    n_missing: int

    @property
    def n_informative(self) -> int:
        return self.n_consistent + self.n_errors

    @property
    def error_rate(self) -> float | None:
        """% of informative sites that break Mendelian inheritance."""
        return 100 * self.n_errors / self.n_informative if self.n_informative else None


class MendelianParser(Parser):
    """Reads `bcftools +mendelian2 -m c` (one trio per file)."""

    tool, category = "bcftools +mendelian2", "trio"

    def result(self) -> MendelianResult:
        counts: dict[str, int] = {}
        trio = None
        for line in self.path.read_text().splitlines():
            fields = line.split("\t")
            if fields[0] in ("ngood_alt", "nmerr", "nmissing"):
                counts[fields[0]] = int(fields[1])
            elif fields[0] == "TRIO":
                trio = ",".join(fields[2:5])
        missing = {"ngood_alt", "nmerr", "nmissing"} - set(counts)
        if missing or trio is None:
            raise ValueError(f"{self.path}: not a mendelian2 count file (missing {sorted(missing) or 'TRIO'})")
        return MendelianResult(trio, counts["ngood_alt"], counts["nmerr"], counts["nmissing"])

    def parse(self) -> list[Metric]:
        r = self.result()
        return [
            self.metric("mendelian_informative_sites", float(r.n_informative), "sites"),
            self.metric("mendelian_errors", float(r.n_errors), "sites"),
            self.metric("mendelian_error_rate", r.error_rate, "%"),
        ]
