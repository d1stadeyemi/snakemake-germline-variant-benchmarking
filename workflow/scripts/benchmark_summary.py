"""Combine hap.py outputs into two tidy tables.

benchmark_summary.tsv  one row per caller x sample x variant type (PASS calls,
                       whole evaluation region)
benchmark_strata.tsv   the same, split by GIAB stratum

Adds `dv_training`: whether DeepVariant's model could have seen these data
in training ("held_out", "partly_seen"), or "not_applicable" for callers
that are not trained on GIAB samples.

Called by rule benchmark_summary (Snakemake `script:` directive).
"""
import sys
from pathlib import Path

import pandas as pd

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

# hap.py column -> our column
COLUMNS = {
    "TRUTH.TOTAL": "truth_total",
    "TRUTH.TP": "tp",
    "TRUTH.FN": "fn",
    "QUERY.TOTAL": "query_total",
    "QUERY.FP": "fp",
    "FP.gt": "fp_gt",
    "METRIC.Recall": "recall",
    "METRIC.Precision": "precision",
    "METRIC.F1_Score": "f1",
}


def dv_training(caller: str, sample: str, stratum: str = "all") -> str:
    """Could DeepVariant have seen this sample/region during training?"""
    p = snakemake.params
    if caller != "deepvariant":
        return "not_applicable"
    if sample in p.holdout_samples or stratum == p.holdout_stratum:
        return "held_out"
    if set(p.scope_contigs) <= set(p.holdout_contigs):
        return "held_out"
    return "partly_seen"


def tidy(df: pd.DataFrame, path: str) -> pd.DataFrame:
    missing = [c for c in COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: hap.py columns missing: {missing}")
    df = df.rename(columns=COLUMNS)
    df["type"] = df["Type"].str.lower().replace({"indel": "indel", "snp": "snv"})
    return df


def read_one(caller: str, sample: str):
    happy_dir = Path(snakemake.input.summaries[0]).parent
    base = happy_dir / f"{sample}.{caller}"

    s = pd.read_csv(f"{base}.summary.csv")
    s = tidy(s[s["Filter"] == "PASS"].copy(), f"{base}.summary.csv")
    s["stratum"] = "all"

    e = pd.read_csv(f"{base}.extended.csv")
    keep = (e["Filter"] == "PASS") & (e["Subtype"] == "*") & (e["Genotype"] == "*")
    if "QQ" in e.columns:
        keep &= e["QQ"].astype(str) == "*"
    e = tidy(e[keep].copy(), f"{base}.extended.csv")
    e["stratum"] = e["Subset"].replace({"*": "all"})

    for df in (s, e):
        df["run"] = snakemake.params.run
        df["caller"] = caller
        df["sample"] = sample
        df["dv_training"] = [dv_training(caller, sample, st) for st in df["stratum"]]
    return s, e


def main() -> None:
    order = ["run", "caller", "sample", "type", "stratum", *COLUMNS.values(), "dv_training"]
    summaries, strata = [], []
    for caller in snakemake.params.callers:
        for sample in snakemake.params.samples:
            s, e = read_one(caller, sample)
            summaries.append(s[order])
            strata.append(e[order])

    summary = pd.concat(summaries).drop(columns="stratum")
    strata = pd.concat(strata)
    summary.to_csv(snakemake.output.summary, sep="\t", index=False, float_format="%.4f")
    strata.to_csv(snakemake.output.strata, sep="\t", index=False, float_format="%.4f")

    print(summary.to_string(index=False))
    print(f"\n{len(strata)} stratum rows written to {snakemake.output.strata}")


with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    main()
