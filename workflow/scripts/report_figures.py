"""Report figures for one run (Stage 11).

benchmark_overview.png   F1 per caller, SNVs and indels, one point per sample
benchmark_strata.png     F1 per GIAB stratum, SNVs and indels
qc_dashboard.png         every thresholded sample metric against its limits
run_qc_zscores.png       robust z-score of every sample x metric (run QC)
performance.png          job-hours and peak memory per pipeline step

All figures are drawn at 7.2 in wide (a full page / README width) with a
three-size type ladder (9 / 8 / 7 pt). Titles are computed from the data so
they stay true for any run. Called by rule report_figures (`script:`).
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402

snakemake = snakemake  # noqa: F821  (injected by Snakemake)
sys.path.insert(0, "src")
from germlineqc.thresholds import load_thresholds  # noqa: E402

WIDTH = 7.2
CALLER_COLOR = {"deepvariant": "#2166ac", "gatk": "#e08214"}  # blue / orange: CVD-safe
CALLER_NAME = {"deepvariant": "DeepVariant", "gatk": "GATK HaplotypeCaller"}
META_GREY = "#666666"
WARN_FILL, FAIL_FILL = "#fdeccd", "#f6d0cc"
STATUS_STYLE = {  # shape as well as colour, so status survives greyscale and CVD
    "PASS": dict(marker="o", color="#333333"),
    "WARN": dict(marker="^", color="#c77c02"),
    "FAIL": dict(marker="X", color="#b2182b"),
    "NA": dict(marker="o", color="#bbbbbb"),
}
STRATUM_NAME = {
    "all": "All evaluation regions",
    "notinalldifficultregions": "Easy regions",
    "alldifficultregions": "All difficult regions",
    "lowmappabilityall": "Low mappability",
    "segdups": "Segmental duplications",
    "AllTandemRepeatsandHomopolymers_slop5": "Tandem repeats and homopolymers",
    "AllHomopolymers_ge7bp_imperfectge11bp_slop5": "Homopolymers (7 bp or longer)",
    "gclt25orgt65_slop50": "Extreme GC (<25% or >65%)",
    "refseq_cds": "Coding sequence (RefSeq)",
    "deepvariant_training_holdout": "chr20-22 (DeepVariant held out)",
}
METRIC_NAME = {
    "pct_q30": "Q30 bases (%)", "pct_reads_kept": "Reads kept (%)",
    "pct_mapped": "Mapped (%)", "pct_properly_paired": "Properly paired (%)",
    "pct_duplicates": "Duplicates (%)", "median_insert_size": "Insert size (bp)",
    "mean_target_depth": "Mean depth (x)", "pct_target_20x": "Bases >= 20x (%)",
    "pct_target_30x": "Bases >= 30x (%)", "pct_on_near_target": "On/near target (%)",
    "fold80_penalty": "Fold-80 penalty", "pct_zero_cvg_targets": "Zero-coverage targets (%)",
    "ti_tv": "Ti/Tv (targets)", "het_hom_ratio": "Het / hom-alt",
}


def style() -> None:
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.titleweight": "regular", "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "savefig.dpi": 300, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "font.family": "DejaVu Sans",
    })


def letter(ax, text: str) -> None:
    ax.text(-0.14, 1.04, text, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def callers_in(df: pd.DataFrame) -> list[str]:
    order = ["deepvariant", "gatk"]
    return [c for c in order if c in set(df["caller"])] + sorted(set(df["caller"]) - set(order))


# ---- 1. benchmark overview ----------------------------------------------------
def benchmark_overview(summary: pd.DataFrame, holdout: list[str], out: Path) -> None:
    callers = callers_in(summary)
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.8))
    rng = np.random.default_rng(1)
    for ax, (vtype, label), tag in zip(axes, [("snv", "SNVs"), ("indel", "Indels")], "ab"):
        d = summary[summary["type"] == vtype]
        medians = {}
        for i, c in enumerate(callers):
            dc = d[d["caller"] == c]
            x = i + rng.uniform(-0.09, 0.09, len(dc))
            for xi, (_, r) in zip(x, dc.iterrows()):
                held = r["sample"] in holdout
                ax.scatter(xi, r["f1"], s=26, zorder=3, linewidths=1.2,
                           facecolors="white" if held else CALLER_COLOR.get(c, "k"),
                           edgecolors=CALLER_COLOR.get(c, "k"))
            medians[c] = dc["f1"].median()
            ax.plot([i - 0.25, i + 0.25], [medians[c]] * 2, color="black", lw=1.6, zorder=4)
            ax.text(i + 0.29, medians[c], f"{medians[c]:.3f}", va="center", fontsize=8)
        ax.set_xticks(range(len(callers)), [CALLER_NAME.get(c, c) for c in callers])
        ax.set_xlim(-0.6, len(callers) - 0.4)
        ax.set_ylabel("F1 (PASS calls vs GIAB)")
        ax.margins(y=0.15)
        ax.set_title(label)
        letter(ax, tag)
    n = summary["sample"].nunique()
    handles = [plt.Line2D([], [], ls="", marker="o", mfc="white", mec=META_GREY, label=f"{s} (not in DeepVariant training)")
               for s in holdout if s in set(summary["sample"])]
    handles.append(plt.Line2D([], [], color="black", lw=1.6, label=f"median of {n} samples"))
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), bbox_to_anchor=(0.5, -0.06))
    med = summary.groupby(["type", "caller"])["f1"].median()
    types = [t for t in ("snv", "indel") if t in med.index.get_level_values(0)]
    if len(callers) > 1 and types:
        gaps = ", ".join(f"{med[t].max() - med[t].min():.3f} for {'SNVs' if t == 'snv' else 'indels'}" for t in types)
        best = CALLER_NAME.get(med[types[-1]].idxmax(), med[types[-1]].idxmax()).split()[0]
        title = f"Accuracy against GIAB: median F1 gap between callers {gaps} (higher: {best})"
    else:
        title = "Accuracy against GIAB (median F1 per caller)"
    fig.suptitle(title, x=0.01, ha="left", fontsize=9)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(out)
    plt.close(fig)


# ---- 2. strata ------------------------------------------------------------------
def benchmark_strata(strata: pd.DataFrame, min_truth: int, out: Path) -> None:
    d = strata[~strata["stratum"].str.startswith("TS_")].copy()
    callers = callers_in(d)
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.6), sharey=True)
    big = d.groupby(["type", "stratum"])["truth_total"].median()
    order = [s for s in STRATUM_NAME if s in set(d["stratum"])]
    order += sorted(set(d["stratum"]) - set(order))
    for ax, (vtype, label), tag in zip(axes, [("snv", "SNVs"), ("indel", "Indels")], "ab"):
        keep = [s for s in order if big.get((vtype, s), 0) >= min_truth]
        y = {s: len(keep) - 1 - i for i, s in enumerate(keep)}
        for j, c in enumerate(callers):
            dc = d[(d["type"] == vtype) & (d["caller"] == c) & d["stratum"].isin(keep)]
            off = (j - (len(callers) - 1) / 2) * 0.22
            ax.scatter(dc["f1"], [y[s] + off for s in dc["stratum"]], s=10, alpha=0.45,
                       color=CALLER_COLOR.get(c, "k"), linewidths=0, zorder=2)
            med = dc.groupby("stratum")["f1"].median()
            ax.scatter(med.values, [y[s] + off for s in med.index], s=34, marker="D",
                       color=CALLER_COLOR.get(c, "k"), edgecolors="white", linewidths=0.6,
                       zorder=3, label=CALLER_NAME.get(c, c))
        ax.set_yticks(list(y.values()), [STRATUM_NAME.get(s, s) for s in y])
        ax.set_xlabel("F1")
        ax.margins(x=0.06)
        ax.grid(axis="x", color="#eeeeee", lw=0.6, zorder=0)
        ax.set_title(label)
        letter(ax, tag)
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=len(lab), bbox_to_anchor=(0.5, -0.02),
               handletextpad=0.2, title="Diamond: median of samples; dots: individual samples",
               title_fontsize=8)
    worst = d.groupby(["type", "caller", "stratum"])["f1"].median()
    worst = worst[[big.get((t, st), 0) >= min_truth for t, _, st in worst.index]].dropna()
    if len(worst):
        lo_t, lo_c, lo_s = worst.idxmin()
        title = (f"F1 by genomic context: lowest is {CALLER_NAME.get(lo_c, lo_c).split()[0]} "
                 f"{'indels' if lo_t == 'indel' else 'SNVs'} in {STRATUM_NAME.get(lo_s, lo_s).lower()} "
                 f"({worst.min():.2f})")
    else:
        title = f"F1 by genomic context: no stratum has {min_truth} or more truth variants in this run"
    fig.suptitle(title, x=0.01, ha="left", fontsize=9)
    fig.tight_layout(w_pad=1.0, rect=(0, 0.1, 1, 0.95))
    fig.savefig(out)
    plt.close(fig)


# ---- 3. QC dashboard ------------------------------------------------------------
def qc_dashboard(long: pd.DataFrame, thresholds: dict, out: Path) -> None:
    metrics = [m for m in METRIC_NAME if m in thresholds and m in set(long["metric"])]
    ncol = 4
    nrow = int(np.ceil(len(metrics) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(WIDTH, 1.45 * nrow + 0.9))
    axes = np.atleast_1d(axes).ravel()
    samples = list(dict.fromkeys(long["sample"]))
    for k, (ax, m) in enumerate(zip(axes, metrics)):
        bottom = k + ncol >= len(metrics)  # nothing below this panel
        d = long[long["metric"] == m].set_index("sample").reindex(samples)
        vals = pd.to_numeric(d["value"], errors="coerce")
        t = thresholds[m]
        lims = [t.warn, t.fail] if t.direction != "range" else [*t.warn, *t.fail]
        finite = vals.dropna().tolist()
        if not finite:
            ax.set_axis_off()
            continue
        # Show the data and the nearest limit(s), not distant ones.
        near = sorted(lims, key=lambda L: min(abs(L - v) for v in finite))[:2]
        lo, hi = min(finite + near[:1]), max(finite + near[:1])
        pad = (hi - lo) * 0.25 or abs(hi) * 0.05 or 1
        ylo, yhi = lo - pad, hi + pad
        if t.direction == "min":
            ax.axhspan(ylo, t.fail, color=FAIL_FILL, lw=0); ax.axhspan(t.fail, t.warn, color=WARN_FILL, lw=0)
        elif t.direction == "max":
            ax.axhspan(t.fail, yhi, color=FAIL_FILL, lw=0); ax.axhspan(t.warn, t.fail, color=WARN_FILL, lw=0)
        else:
            for a, b, col in [(ylo, t.fail[0], FAIL_FILL), (t.fail[0], t.warn[0], WARN_FILL),
                              (t.warn[1], t.fail[1], WARN_FILL), (t.fail[1], yhi, FAIL_FILL)]:
                ax.axhspan(a, b, color=col, lw=0)
        for i, s in enumerate(samples):
            st = STATUS_STYLE.get(d.loc[s, "status"], STATUS_STYLE["NA"])
            ax.scatter(i, vals[s], s=22, zorder=3, **st)
        ax.set_ylim(ylo, yhi)
        ax.set_xlim(-0.6, len(samples) - 0.4)
        ax.set_xticks(range(len(samples)), samples if bottom else [], rotation=90)
        ax.set_title(METRIC_NAME[m], fontsize=8)
    for ax in axes[len(metrics):]:
        ax.set_axis_off()
    handles = [plt.Line2D([], [], ls="", markersize=6, label=k, **{("mfc" if a == "color" else a): v for a, v in s.items()})
               for k, s in STATUS_STYLE.items() if k != "NA"]
    handles += [plt.Rectangle((0, 0), 1, 1, color=WARN_FILL, label="warn zone"),
                plt.Rectangle((0, 0), 1, 1, color=FAIL_FILL, label="fail zone")]
    for h in handles[:3]:
        h.set_markeredgecolor(h.get_markerfacecolor())
    fig.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.03))
    worst = long.groupby("sample")["status"].agg(lambda s: max(s, key=lambda x: ["NA", "PASS", "WARN", "FAIL"].index(x)))
    n_flag = int((worst != "PASS").sum())
    fig.suptitle(f"Sample QC: {len(samples) - n_flag} of {len(samples)} samples pass every threshold",
                 x=0.01, ha="left", fontsize=9)
    fig.tight_layout(rect=(0, 0.03, 1, 0.97), h_pad=0.6, w_pad=0.8)
    fig.savefig(out)
    plt.close(fig)


# ---- 4. run QC z-scores ---------------------------------------------------------
def run_qc_zscores(outl: pd.DataFrame, cutoff: float, out: Path) -> None:
    z = outl.pivot(index="sample", columns="metric", values="robust_z").astype(float)
    z = z[[m for m in METRIC_NAME if m in z.columns] + sorted(set(z.columns) - set(METRIC_NAME))]
    z = z.loc[:, z.abs().max() > 0]  # drop metrics with no spread at all
    fig, ax = plt.subplots(figsize=(WIDTH, 0.42 * len(z) + 1.6))
    vmax = max(cutoff * 1.2, float(np.nanmax(np.abs(z.values))) if z.size else cutoff)
    im = ax.imshow(z.values, cmap="RdBu_r", norm=TwoSlopeNorm(0, -vmax, vmax), aspect="auto")
    for i in range(z.shape[0]):
        for j in range(z.shape[1]):
            v = z.iat[i, j]
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7,
                    color="white" if abs(v) > 0.6 * vmax else "black",
                    fontweight="bold" if abs(v) > cutoff else "regular")
    ax.set_yticks(range(len(z)), z.index)
    ax.set_xticks(range(z.shape[1]), [METRIC_NAME.get(m, m.replace("_", " ")) for m in z.columns],
                  rotation=45, ha="right")
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.set_label(f"Robust z (|z| > {cutoff:g} flagged)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    n_out = int((z.abs() > cutoff).values.sum())
    ax.set_title(f"Run QC: {n_out} sample-metric value{'s' if n_out != 1 else ''} beyond |z| = {cutoff:g} "
                 f"(median/MAD across {len(z)} samples)")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


# ---- 5. performance -------------------------------------------------------------
def performance(perf: pd.DataFrame, out: Path) -> None:
    p = perf.copy()
    p["label"] = np.where(p["scope"].str.startswith("setup"), p["rule"] + " (one-time setup)", p["rule"])
    p = p.iloc[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 0.24 * len(p) + 1.2), sharey=True,
                             gridspec_kw={"width_ratios": [1.4, 1]})
    y = np.arange(len(p))
    axes[0].barh(y, p["job_hours"], color="#4d4d4d", height=0.65)
    axes[0].set_yticks(y, p["label"])
    axes[0].set_xlabel("Job-hours (sum over jobs)")
    total = perf.loc[~perf["scope"].str.startswith("setup"), "job_hours"].sum()
    top = perf.loc[perf["job_hours"].idxmax()]
    axes[0].set_title("Time")
    axes[1].barh(y, p["peak_mem_gb"], color="#9e9e9e", height=0.65)
    axes[1].set_xlabel("Peak memory of one job (GB)")
    axes[1].set_title("Memory")
    for ax, tag in zip(axes, "ab"):
        ax.margins(x=0.04)
        letter(ax, tag)
    fig.suptitle(f"Compute per run (excluding one-time setup): {total:.1f} job-hours; "
                 f"most time in {top['rule']}", x=0.01, ha="left", fontsize=9)
    fig.tight_layout(w_pad=1.0, rect=(0, 0, 1, 0.96))
    fig.savefig(out)
    plt.close(fig)


def main() -> None:
    style()
    i, o, p = snakemake.input, snakemake.output, snakemake.params
    summary = pd.read_csv(i.summary, sep="\t")
    strata = pd.read_csv(i.strata, sep="\t")
    long = pd.read_csv(i.sample_qc, sep="\t", dtype=str, keep_default_na=False)
    outl = pd.read_csv(i.outliers, sep="\t")
    perf = pd.read_csv(i.performance, sep="\t")
    benchmark_overview(summary, p.holdout_samples, Path(o.overview))
    benchmark_strata(strata, p.min_truth, Path(o.strata))
    qc_dashboard(long, load_thresholds(i.thresholds, "sample"), Path(o.qc))
    run_qc_zscores(outl, p.z, Path(o.zscores))
    performance(perf, Path(o.performance))
    print("figures written:", *o, sep="\n  ")


with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    main()
