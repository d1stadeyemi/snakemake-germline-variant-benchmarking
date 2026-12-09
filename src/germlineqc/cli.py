"""Command-line interface.

    germlineqc sample  --sample HG002 --expected-sex male --fastp ... --out HG002.tsv
    germlineqc merge   --inputs a.tsv b.tsv ... --wide sample_qc.tsv --long sample_qc_long.tsv

`python -m germlineqc` works the same way.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from germlineqc import __version__
from germlineqc.sample import RECORD_FIELDS, SampleQC
from germlineqc.status import QCStatus
from germlineqc.thresholds import load_thresholds


def cmd_sample(args: argparse.Namespace) -> int:
    qc = SampleQC.from_files(
        sample_id=args.sample,
        expected_sex=args.expected_sex,
        fastp=args.fastp,
        samtools_stats=args.samtools_stats,
        dup_metrics=args.dup_metrics,
        hs_metrics=args.hs_metrics,
        mosdepth_summary=args.mosdepth_summary,
        mosdepth_thresholds=args.mosdepth_thresholds,
        mosdepth_regions=args.mosdepth_regions,
        bcftools_stats=args.bcftools_stats,
    )
    qc.evaluate(load_thresholds(args.thresholds, "sample"))
    qc.write_tsv(args.out)
    flagged = ", ".join(qc.failing()) or "none"
    print(f"{args.sample}: {qc.status} (flagged: {flagged})")
    return 0


def read_records(paths: list[str]) -> list[dict[str, str]]:
    records = []
    for p in paths:
        with open(p, newline="") as fh:
            records += list(csv.DictReader(fh, delimiter="\t"))
    return records


def cmd_merge(args: argparse.Namespace) -> int:
    records = read_records(args.inputs)
    samples = list(dict.fromkeys(r["sample"] for r in records))
    metrics = list(dict.fromkeys(r["metric"] for r in records))

    with open(args.long, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=RECORD_FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(records)

    by_sample: dict[str, dict[str, dict[str, str]]] = {s: {} for s in samples}
    for r in records:
        by_sample[r["sample"]][r["metric"]] = r

    header = ["sample", "overall_status", "n_warn", "n_fail", "flagged_metrics"]
    for m in metrics:
        header += [m, f"{m}_status"]
    with open(args.wide, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        for s in samples:
            rows = by_sample[s]
            statuses = [QCStatus(r["status"]) for r in rows.values()]
            flagged = [m for m, r in rows.items() if r["status"] in ("WARN", "FAIL")]
            line = [
                s,
                str(QCStatus.worst(statuses)),
                sum(st is QCStatus.WARN for st in statuses),
                sum(st is QCStatus.FAIL for st in statuses),
                ",".join(flagged) or "none",
            ]
            for m in metrics:
                r = rows.get(m, {})
                line += [r.get("value", "NA"), r.get("status", "NA")]
            w.writerow(line)
    print(f"merged {len(samples)} samples x {len(metrics)} metrics -> {args.wide}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="germlineqc", description=__doc__.split("\n")[0])
    p.add_argument("--version", action="version", version=f"germlineqc {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("sample", help="QC one sample from its tool outputs")
    s.add_argument("--sample", required=True)
    s.add_argument("--expected-sex", required=True, choices=["male", "female"])
    s.add_argument("--thresholds", required=True, type=Path)
    for name in (
        "fastp", "samtools-stats", "dup-metrics", "hs-metrics", "mosdepth-summary",
        "mosdepth-thresholds", "mosdepth-regions", "bcftools-stats",
    ):
        s.add_argument(f"--{name}", required=True, type=Path)
    s.add_argument("--out", required=True, type=Path)
    s.set_defaults(func=cmd_sample)

    m = sub.add_parser("merge", help="combine per-sample QC tables")
    m.add_argument("--inputs", required=True, nargs="+")
    m.add_argument("--wide", required=True, type=Path, help="one row per sample")
    m.add_argument("--long", required=True, type=Path, help="one row per sample x metric")
    m.set_defaults(func=cmd_merge)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (FileNotFoundError, ValueError) as e:
        print(f"germlineqc: error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
