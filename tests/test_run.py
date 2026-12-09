import csv

import pytest

from germlineqc import QCStatus, RunQC, Threshold
from germlineqc.cli import main
from germlineqc.mendelian import MendelianParser, MendelianResult
from germlineqc.run import RobustStats, robust_z


# ---- robust statistics ---------------------------------------------------------
def test_robust_stats():
    st = RobustStats.of([1.0, 2.0, 3.0, 4.0, 100.0])
    assert st.median == 3.0
    assert st.mad == 1.0  # |x - 3| = 2,1,0,1,97 -> median 1


def test_outlier_stands_out_but_does_not_move_the_reference():
    st = RobustStats.of([100.0, 101.0, 99.0, 100.5, 30.0])
    assert st.median == 100.0                              # barely moved by 30
    assert robust_z(30.0, st, mad_floor=0) < -3.5          # flagged
    assert abs(robust_z(101.0, st, mad_floor=0)) < 3.5     # not flagged


def test_mad_floor_ignores_trivial_differences():
    # Four samples within 0.001 of each other; a fifth 0.03 points lower.
    st = RobustStats.of([99.980, 99.981, 99.980, 99.981, 99.950])
    assert abs(robust_z(99.950, st, mad_floor=0)) > 3.5     # tiny MAD exaggerates
    assert abs(robust_z(99.950, st, mad_floor=0.01)) < 0.1  # floor at 1% of median


def test_no_spread_gives_zero():
    st = RobustStats.of([0.0, 0.0, 0.0])
    assert robust_z(0.0, st) == 0.0


# ---- RunQC -----------------------------------------------------------------------
def records(values: dict[str, float], status: dict[str, str] | None = None, metric="mean_target_depth"):
    status = status or {}
    return [
        {"sample": s, "category": "coverage", "metric": metric, "value": str(v), "unit": "x",
         "status": status.get(s, "PASS"), "warn_limit": "", "fail_limit": "", "source": "test"}
        for s, v in values.items()
    ]


def test_run_flags_the_low_coverage_sample():
    run = RunQC(records({"A": 110, "B": 108, "C": 112, "D": 40}))
    out = run.outliers()
    assert [(r["sample"], r["metric"]) for r in out] == [("D", "mean_target_depth")]


def test_pct_samples_passing_counts_warn_as_passing():
    run = RunQC(records({"A": 1, "B": 1, "C": 1, "D": 1}, {"B": "WARN", "D": "FAIL"}))
    assert run.pct_samples_passing() == 75.0
    assert run.sample_status()["D"] is QCStatus.FAIL


def test_run_checks_and_status():
    run = RunQC(records({"A": 110, "B": 108, "C": 112, "D": 40}))
    thresholds = {
        "pct_samples_passing": Threshold("pct_samples_passing", "min", 100.0, 75.0),
        "n_outliers": Threshold("n_outliers", "max", 0, 3),
        "mendelian_error_rate": Threshold("mendelian_error_rate", "max", 1.0, 2.0),
    }
    trio = MendelianResult("HG002,HG003,HG004", n_consistent=995, n_errors=5, n_missing=0)
    checks = {c.name: c for c in run.checks(thresholds, [trio])}
    assert checks["n_outliers"].status is QCStatus.WARN          # one outlier
    assert checks["mendelian_error_rate"].value == pytest.approx(0.5)
    assert checks["mendelian_error_rate"].status is QCStatus.PASS
    assert RunQC.status(list(checks.values())) is QCStatus.WARN


def test_unknown_run_threshold_is_an_error():
    run = RunQC(records({"A": 1, "B": 2, "C": 3}))
    with pytest.raises(ValueError, match="unknown checks"):
        run.checks({"typo": Threshold("typo", "min", 1, 0)})


# ---- Mendelian -------------------------------------------------------------------
def test_mendelian_parser_on_real_output(data):
    r = MendelianParser(data / "trio.mendelian.txt").result()
    assert r.trio == "KID,DAD,MOM"
    assert (r.n_consistent, r.n_errors, r.n_missing) == (2, 2, 1)
    assert r.error_rate == 50.0  # 2 errors of 4 informative sites


def test_mendelian_parser_rejects_other_files(data):
    with pytest.raises(ValueError, match="mendelian2"):
        MendelianParser(data / "HG002.stats.txt").result()


# ---- CLI -------------------------------------------------------------------------
def test_cli_run(tmp_path, data):
    long = tmp_path / "long.tsv"
    rows = records({"A": 110, "B": 108, "C": 112, "D": 40})
    with open(long, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    prefix = tmp_path / "run_qc"
    code = main([
        "run", "--long", str(long),
        "--thresholds", str(data.parent.parent / "config" / "qc_thresholds.yaml"),
        "--mendelian", str(data / "trio.mendelian.txt"),
        "--out-prefix", str(prefix),
    ])
    assert code == 0
    summary = {r["metric"]: r for r in csv.DictReader(open(f"{prefix}_summary.tsv"), delimiter="\t")}
    assert summary["mendelian_error_rate"]["status"] == "FAIL"   # 50% in the toy trio
    assert summary["run_status"]["value"] == "FAIL"
    metrics = list(csv.DictReader(open(f"{prefix}_metrics.tsv"), delimiter="\t"))
    assert metrics[0]["n_outliers"] == "1"
