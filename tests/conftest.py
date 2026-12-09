"""Shared fixtures: real HG002 chr20 test-run outputs in tests/data."""

import gzip
from pathlib import Path

import pytest

DATA = Path(__file__).parent / "data"


@pytest.fixture
def data() -> Path:
    return DATA


@pytest.fixture
def sample_files(data) -> dict[str, Path]:
    return {
        "fastp": data / "HG002.fastp.json",
        "samtools_stats": data / "HG002.stats.txt",
        "dup_metrics": data / "HG002.dup_metrics.txt",
        "hs_metrics": data / "HG002.hs_metrics.txt",
        "mosdepth_summary": data / "HG002.mosdepth.summary.txt",
        "mosdepth_thresholds": data / "HG002.thresholds.bed.gz",
        "mosdepth_regions": data / "HG002.regions.bed.gz",
        "bcftools_stats": data / "HG002.deepvariant.stats.txt",
    }


@pytest.fixture
def make_regions(tmp_path):
    """Write a tiny mosdepth regions.bed.gz with chosen depths per chromosome."""

    def _make(depths: dict[str, float]) -> Path:
        path = tmp_path / "regions.bed.gz"
        with gzip.open(path, "wt") as fh:
            for i, (chrom, depth) in enumerate(depths.items()):
                fh.write(f"{chrom}\t{i * 1000}\t{i * 1000 + 500}\t{depth:.2f}\n")
        return path

    return _make
