import csv

import pytest

from germlineqc import QCStatus, SampleQC, Threshold
from germlineqc.cli import main
from germlineqc.sex import SexCheck

AUTO = {f"chr{i}": 100.0 for i in range(1, 4)}


# ---- sex check ---------------------------------------------------------------
@pytest.mark.parametrize(
    "x, y, expected_sex, inferred, status",
    [
        (50.0, 30.0, "male", "male", QCStatus.PASS),
        (100.0, 0.5, "female", "female", QCStatus.PASS),
        (100.0, 0.5, "male", "female", QCStatus.FAIL),  # sample swap
        (60.0, 7.0, "male", "ambiguous", QCStatus.WARN),
    ],
)
def test_sex_check(make_regions, x, y, expected_sex, inferred, status):
    path = make_regions({**AUTO, "chrX": x, "chrY": y})
    sc = SexCheck(path, expected_sex)
    assert sc.infer() == inferred
    assert sc.metrics()[-1].status is status


def test_sex_check_is_na_without_sex_chromosomes(make_regions):
    sc = SexCheck(make_regions({"chr20": 100.0}), "male")
    assert sc.infer() == "NA"
    assert sc.metrics()[-1].status is QCStatus.NA


# ---- SampleQC ----------------------------------------------------------------
def test_sample_qc_passes_real_hg002(sample_files, data):
    from germlineqc import load_thresholds

    qc = SampleQC.from_files("HG002", "male", **{k: str(v) for k, v in sample_files.items()})
    qc.evaluate(load_thresholds(data.parent.parent / "config" / "qc_thresholds.yaml"))
    assert qc.status is QCStatus.PASS
    assert qc.failing() == []


def test_a_tight_threshold_flags_the_sample(sample_files):
    qc = SampleQC.from_files("HG002", "male", **{k: str(v) for k, v in sample_files.items()})
    qc.evaluate({"pct_duplicates": Threshold("pct_duplicates", "max", warn=10.0, fail=15.0)})
    assert qc.status is QCStatus.FAIL  # 16.45% duplicates
    assert qc.failing() == ["pct_duplicates"]


def test_threshold_for_unknown_metric_is_an_error(sample_files):
    qc = SampleQC.from_files("HG002", "male", **{k: str(v) for k, v in sample_files.items()})
    with pytest.raises(ValueError, match="unknown metrics"):
        qc.evaluate({"pct_typo": Threshold("pct_typo", "min", 1.0, 0.5)})


# ---- CLI ---------------------------------------------------------------------
def run_sample_cli(sample_files, data, out, sample="HG002"):
    args = ["sample", "--sample", sample, "--expected-sex", "male",
            "--thresholds", str(data.parent.parent / "config" / "qc_thresholds.yaml"),
            "--out", str(out)]
    for key, path in sample_files.items():
        args += [f"--{key.replace('_', '-')}", str(path)]
    return main(args)


def test_cli_sample_then_merge(sample_files, data, tmp_path):
    a, b = tmp_path / "A.tsv", tmp_path / "B.tsv"
    assert run_sample_cli(sample_files, data, a, "A") == 0
    assert run_sample_cli(sample_files, data, b, "B") == 0

    wide, long = tmp_path / "wide.tsv", tmp_path / "long.tsv"
    assert main(["merge", "--inputs", str(a), str(b), "--wide", str(wide), "--long", str(long)]) == 0

    rows = list(csv.DictReader(open(wide), delimiter="\t"))
    assert [r["sample"] for r in rows] == ["A", "B"]
    assert rows[0]["overall_status"] == "PASS"
    assert rows[0]["mean_target_depth"] == "110.1"
    assert rows[0]["mean_target_depth_status"] == "PASS"
    assert len(list(csv.DictReader(open(long), delimiter="\t"))) == 2 * 23


def test_cli_reports_missing_input(sample_files, data, tmp_path, capsys):
    sample_files = {**sample_files, "fastp": tmp_path / "missing.json"}
    assert run_sample_cli(sample_files, data, tmp_path / "x.tsv") == 1
    assert "not found" in capsys.readouterr().err
