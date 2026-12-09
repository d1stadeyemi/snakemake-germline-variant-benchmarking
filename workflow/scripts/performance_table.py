"""Aggregate Snakemake benchmark files into one table: time and memory per rule.

Snakemake writes one TSV per job for every rule with a `benchmark:` directive
(columns s, h:m:s, max_rss [MB], ..., cpu_time [s]). Jobs of the same rule
(samples, chunks) are summed into job-hours and CPU-hours; peak memory is the
largest job's. Shared one-time setup (downloads, indexes) is in its own scope.

Called by rule performance_table (Snakemake `script:` directive).
"""
import re
import sys
from pathlib import Path

import pandas as pd

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

# Rule order for the table: setup, then the pipeline stages in order.
STAGE = {
    "download_reference": "1 setup", "download_truth": "1 setup",
    "download_stratifications": "1 setup", "download_fastq": "1 setup",
    "make_test_fastq": "1 setup", "bwa_mem2_index": "1 setup",
    "bwa_index": "1 setup", "rtg_sdf": "1 setup",
    "fastp": "2 read QC", "align": "3 alignment", "mark_duplicates": "4 dedup",
    "mosdepth": "5 alignment QC", "samtools_stats": "5 alignment QC",
    "hs_metrics": "5 alignment QC",
    "haplotype_caller": "6 GATK", "gather_gvcfs": "6 GATK",
    "genotype_gvcf": "6 GATK", "hard_filter": "6 GATK",
    "deepvariant": "7 DeepVariant", "happy": "8 benchmarking",
    "trio_joint_call": "10 run QC",
}


def rule_of(path: Path, bench_root: Path, tokens: list[str]) -> str:
    """Rule name from a benchmark file's path.

    Run benchmarks:      benchmarks/<run>/<rule>/<sample>[.<chunk>].tsv
    Trio benchmarks:     benchmarks/<run>/trio/<child>.joint_call.tsv
    Setup benchmarks:    benchmarks/resources/<rule>_<sample|ref>[_R1].tsv
    """
    rel = path.relative_to(bench_root)
    if rel.parts[0] == "resources":
        stem = path.stem
        for t in sorted(tokens, key=len, reverse=True):
            stem = re.sub(rf"_{re.escape(t)}(?=_|$)", "", stem)
        return re.sub(r"_R[12]$", "", stem)
    if rel.parts[1] == "trio":
        return "trio_" + path.stem.split(".", 1)[1]
    return rel.parts[1]


def main() -> None:
    bench_root = Path(snakemake.params.bench_root)
    run = snakemake.params.run
    tokens = list(snakemake.params.samples) + list(snakemake.params.ref_tokens)
    files = sorted(bench_root.glob(f"{run}/**/*.tsv")) + sorted(bench_root.glob("resources/*.tsv"))
    rows = []
    for f in files:
        b = pd.read_csv(f, sep="\t")
        rows.append({
            "scope": "setup (shared)" if f.parts[-2] == "resources" else run,
            "rule": rule_of(f, bench_root, tokens),
            "wall_s": b["s"].iloc[-1],
            "max_rss_mb": pd.to_numeric(b["max_rss"], errors="coerce").iloc[-1],
            "cpu_s": pd.to_numeric(b["cpu_time"], errors="coerce").iloc[-1],
        })
    if not rows:
        sys.exit("no benchmark files found")
    jobs = pd.DataFrame(rows)
    table = (
        jobs.groupby(["scope", "rule"])
        .agg(
            n_jobs=("wall_s", "size"),
            job_hours=("wall_s", lambda s: s.sum() / 3600),
            longest_job_min=("wall_s", lambda s: s.max() / 60),
            cpu_hours=("cpu_s", lambda s: s.sum() / 3600),
            peak_mem_gb=("max_rss_mb", lambda s: s.max() / 1024),
        )
        .reset_index()
    )
    table["stage"] = table["rule"].map(STAGE).fillna("other")
    table = table.sort_values(
        ["stage", "rule"], key=lambda c: c.str.extract(r"^(\d+)")[0].astype(float).fillna(99)
        if c.name == "stage" else c
    )
    cols = ["stage", "scope", "rule", "n_jobs", "job_hours", "longest_job_min", "cpu_hours", "peak_mem_gb"]
    table[cols].to_csv(snakemake.output[0], sep="\t", index=False, float_format="%.3f")
    print(table[cols].to_string(index=False))


with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    main()
