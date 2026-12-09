"""Custom-content tables for MultiQC (files ending in _mqc.tsv).

germlineqc_mqc.tsv   one row per sample: overall QC status, flagged metrics
                     and the key metrics with their status
benchmark_mqc.tsv    one row per sample x caller: precision, recall and F1
                     for SNVs and indels against GIAB
run_qc_mqc.tsv       the run-level checks and the run status

Called by rule multiqc_tables (Snakemake `script:` directive).
"""
import sys

import pandas as pd

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

KEY_METRICS = [
    "mean_target_depth", "pct_target_20x", "fold80_penalty", "pct_duplicates",
    "ti_tv", "het_hom_ratio", "sex_check",
]


def header(id_: str, name: str, description: str) -> str:
    # Double quotes, and no double quotes in the text, keep this valid YAML.
    assert '"' not in name + description
    return (
        f'# id: "{id_}"\n# section_name: "{name}"\n'
        f'# description: "{description}"\n# plot_type: "table"\n'
    )


def main() -> None:
    i, o = snakemake.input, snakemake.output

    wide = pd.read_csv(i.sample_qc, sep="\t", dtype=str, keep_default_na=False)
    cols = ["sample", "overall_status", "flagged_metrics"]
    for m in KEY_METRICS:
        if m in wide.columns:
            cols += [m, f"{m}_status"]
    with open(o.sample_qc, "w") as fh:
        fh.write(header("germlineqc_sample_qc", "Sample QC (germlineqc)",
                        "Per-sample metrics with PASS/WARN/FAIL against config/qc_thresholds.yaml"))
        wide[cols].to_csv(fh, sep="\t", index=False)

    b = pd.read_csv(i.benchmark, sep="\t")
    b = b.pivot_table(index=["sample", "caller"], columns="type",
                      values=["precision", "recall", "f1"]).round(4)
    b.columns = [f"{t}_{m}" for m, t in b.columns]
    b = b.reset_index()
    b.insert(0, "sample_caller", b["sample"] + " (" + b["caller"] + ")")
    b = b.drop(columns=["sample", "caller"])
    order = ["sample_caller"] + [f"{t}_{m}" for t in ("snv", "indel") for m in ("precision", "recall", "f1")]
    with open(o.benchmark, "w") as fh:
        fh.write(header("giab_benchmark", "Benchmark vs GIAB v4.2.1 (hap.py)",
                        "PASS calls inside the evaluation regions of each sample"))
        b[[c for c in order if c in b.columns]].to_csv(fh, sep="\t", index=False)

    r = pd.read_csv(i.run_qc, sep="\t", dtype=str, keep_default_na=False)
    with open(o.run_qc, "w") as fh:
        fh.write(header("germlineqc_run_qc", "Run QC (germlineqc)",
                        "Run-level checks: samples passing, robust outliers, trio Mendelian error rate"))
        r[["metric", "value", "unit", "status", "warn_limit", "fail_limit", "source"]].to_csv(
            fh, sep="\t", index=False)
    print("MultiQC tables written")


with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    main()
