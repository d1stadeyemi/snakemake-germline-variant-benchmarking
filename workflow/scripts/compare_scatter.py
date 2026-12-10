"""Before/after of scatter-gather for GATK HaplotypeCaller (Stage 12).

Compares two runs on the same BAMs: the baseline (calling regions in one
chunk) and the scattered run (N chunks, one SLURM job each), using the
Snakemake benchmark files of rules haplotype_caller and gather_gvcfs.

Per sample:
  wall_min     time to a finished gVCF on the critical path: the longest
               chunk plus the gather step. Assumes the chunks run at the
               same time, which they do when the cluster has free cores;
               queue waits are not included.
  job_hours    total job time over all chunks plus the gather.
  cpu_hours    CPU time over the same jobs.

Called by rule scatter_comparison (Snakemake `script:` directive).
"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

snakemake = snakemake  # noqa: F821  (injected by Snakemake)


def read(path: Path) -> pd.Series:
    b = pd.read_csv(path, sep="\t")
    return pd.Series({"s": float(b["s"].iloc[-1]),
                      "cpu": float(pd.to_numeric(b["cpu_time"], errors="coerce").iloc[-1])})


def summarize(bench_dir: Path, samples: list[str], label: str) -> pd.DataFrame:
    rows = []
    for s in samples:
        chunks = sorted((bench_dir / "haplotype_caller").glob(f"{s}.*-of-*.tsv"))
        gather = bench_dir / "gather_gvcfs" / f"{s}.tsv"
        if not chunks or not gather.exists():
            raise FileNotFoundError(f"no haplotype_caller/gather benchmarks for {s} in {bench_dir}")
        n = int(re.search(r"-of-(\d+)", chunks[0].name).group(1))
        c = pd.DataFrame([read(f) for f in chunks])
        g = read(gather)
        rows.append({
            "run": label, "sample": s, "scatter_count": n, "n_jobs": len(c) + 1,
            "wall_min": (c["s"].max() + g["s"]) / 60,
            "job_hours": (c["s"].sum() + g["s"]) / 3600,
            "cpu_hours": (c["cpu"].sum() + g["cpu"]) / 3600,
        })
    return pd.DataFrame(rows)


def figure(df: pd.DataFrame, out: Path) -> None:
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "savefig.dpi": 300, "savefig.bbox": "tight",
    })
    runs = list(dict.fromkeys(df["run"]))
    samples = list(dict.fromkeys(df["sample"]))
    colors = ["#9e9e9e", "#2166ac"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    x = np.arange(len(samples))
    w = 0.38
    for ax, col, label in zip(axes, ["wall_min", "job_hours"],
                              ["Time to gVCF (min)", "Job time (hours)"]):
        for k, r in enumerate(runs):
            d = df[df["run"] == r].set_index("sample").reindex(samples)
            n = int(d["scatter_count"].iloc[0])
            ax.bar(x + (k - 0.5) * w, d[col], w, color=colors[k % 2],
                   label=f"{n} chunk{'s' if n > 1 else ''}")
        ax.set_xticks(x, samples)
        ax.set_ylabel(label)
    axes[0].set_title("Critical path per sample")
    axes[1].set_title("Compute spent")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=len(lab), bbox_to_anchor=(0.5, -0.04))
    for ax, t in zip(axes, "ab"):
        ax.text(-0.16, 1.04, t, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    s = df.pivot(index="sample", columns="run")
    speed = (s["wall_min"][runs[0]] / s["wall_min"][runs[1]]).median()
    cost = (s["job_hours"][runs[1]] / s["job_hours"][runs[0]]).median()
    n = int(df[df["run"] == runs[1]]["scatter_count"].iloc[0])
    fig.suptitle(f"Scattering GATK calling over {n} chunks: {speed:.1f}x shorter critical path, "
                 f"{cost:.2f}x the total job time (medians of {len(samples)} samples)",
                 x=0.01, ha="left", fontsize=9)
    fig.tight_layout(rect=(0, 0.06, 1, 0.93), w_pad=1.5)
    fig.savefig(out)
    plt.close(fig)


def main() -> None:
    p, o = snakemake.params, snakemake.output
    base = summarize(Path(p.baseline_dir), p.samples, "unscattered")
    scat = summarize(Path(p.scattered_dir), p.samples, "scattered")
    df = pd.concat([base, scat], ignore_index=True)
    s = df.pivot(index="sample", columns="run")
    df["speedup_vs_unscattered"] = df["sample"].map(s["wall_min"]["unscattered"] / s["wall_min"]["scattered"])
    df.loc[df["run"] == "unscattered", "speedup_vs_unscattered"] = 1.0
    df.to_csv(o.table, sep="\t", index=False, float_format="%.3f")
    figure(df, Path(o.figure))
    print(df.to_string(index=False))


with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    main()
